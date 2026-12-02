"""Build a Python solver and its initial state from a versioned case."""

import json
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path
from types import MappingProxyType
from typing import TYPE_CHECKING

from bohaemia.boundary_conditions import (
    NetworkInlet,
    NetworkJunction,
    TerminalImpedance,
    VentricularInlet,
    VentricularInletState,
    WindkesselOutlet,
    lossless_junction_fluxes,
)
from bohaemia.case._json import CaseFormatError, Value, unique_object
from bohaemia.discretisation import ElasticFiniteVolume, TaperedElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._stepping import maximum_signal_speed, require_time_interval
from bohaemia.heart import DoubleHillActivation, IdealValve, LeftVentricle, MynardValve, ValveState
from bohaemia.network import ElasticNetworkSolver, NetworkSnapshot, NetworkVessel
from bohaemia.vessel import ExponentialWaveSpeedWallLaw, FluidFriction, VesselState

if TYPE_CHECKING:
    from collections.abc import Iterator, Mapping

    from bohaemia.discretisation.finite_volume import ElasticOperator
    from bohaemia.network import NetworkNode

_SCHEMA_VERSION = 1


@dataclass(frozen=True, slots=True)
class Probe:
    """A location in metres measured downstream from the named vessel's inlet."""

    vessel: str
    position_m: float


@dataclass(frozen=True, slots=True)
class NetworkCase:
    """The solver, initial snapshot, final time and named probe locations of a case."""

    solver: ElasticNetworkSolver
    initial: NetworkSnapshot
    end_time: float
    probes: Mapping[str, Probe]

    def solve(self) -> Iterator[NetworkSnapshot]:
        """Yield the initial snapshot and each accepted solver step."""
        return self.solver.solve(
            self.initial.states,
            start_time=self.initial.time,
            end_time=self.end_time,
            initial_capacitor_pressures=self.initial.capacitor_pressures,
            initial_ventricular_states=self.initial.ventricular_states,
        )


class _NodeKind(StrEnum):
    PRESCRIBED_FLOW = 'prescribed_flow'
    VENTRICULAR_INLET = 'ventricular_inlet'
    LOSSLESS_JUNCTION = 'lossless_junction'
    TERMINAL_IMPEDANCE = 'terminal_impedance'
    WINDKESSEL = 'windkessel'


class _ValveKind(StrEnum):
    IDEAL = 'ideal'
    MYNARD = 'mynard'


def _wall(value: Value, density: float) -> ExponentialWaveSpeedWallLaw:
    fields = value.record(
        'reference_area_m2 reference_pressure_pa reference_wave_speed_m_per_s '
        'alpha gamma_pa_s_per_m'
    )
    with value.context():
        return ExponentialWaveSpeedWallLaw(
            reference_area=fields['reference_area_m2'].number(),
            reference_pressure=fields['reference_pressure_pa'].number(),
            reference_wave_speed=fields['reference_wave_speed_m_per_s'].number(),
            density=density,
            alpha=fields['alpha'].number(),
            gamma=fields['gamma_pa_s_per_m'].number(),
        )


def _taper(
    grid: UniformGrid, inlet: ExponentialWaveSpeedWallLaw, outlet: ExponentialWaveSpeedWallLaw
) -> TaperedElasticFiniteVolume:
    def wall_at(position: float) -> ExponentialWaveSpeedWallLaw:
        fraction = position / grid.length
        complement = 1 - fraction
        return ExponentialWaveSpeedWallLaw(
            complement * inlet.reference_area + fraction * outlet.reference_area,
            complement * inlet.reference_pressure + fraction * outlet.reference_pressure,
            complement * inlet.reference_wave_speed + fraction * outlet.reference_wave_speed,
            inlet.density,
            complement * inlet.alpha + fraction * outlet.alpha,
            complement * inlet.gamma + fraction * outlet.gamma,
        )

    return TaperedElasticFiniteVolume(grid, wall_at)


def _initial_cells(value: Value, operator: ElasticOperator) -> tuple[VesselState, ...]:
    with value.context():
        if isinstance(value.data, list):
            rows = value.array()
            if len(rows) != operator.grid.cell_count:
                value.fail('expected one initial state per grid cell')
            return tuple(_cell(row) for row in rows)

        fields = value.record('pressure_pa flow_m3_per_s')
        pressure, flow = fields['pressure_pa'].number(), fields['flow_m3_per_s'].number()
        walls = (
            operator.cell_walls
            if isinstance(operator, TaperedElasticFiniteVolume)
            else (operator.wall,) * operator.grid.cell_count
        )
        return tuple(VesselState(wall.area(pressure), flow) for wall in walls)


def _cell(value: Value) -> VesselState:
    fields = value.record('area_m2 flow_m3_per_s')
    with value.context():
        return VesselState(fields['area_m2'].number(), fields['flow_m3_per_s'].number())


def _friction(value: Value) -> FluidFriction:
    fields = value.record('dynamic_viscosity_pa_s profile_exponent')
    with value.context():
        return FluidFriction(
            fields['dynamic_viscosity_pa_s'].number(), fields['profile_exponent'].number()
        )


def _vessel(
    value: Value, density: float, start_time: float
) -> tuple[NetworkVessel, tuple[VesselState, ...]]:
    fields = value.record(
        'inlet outlet length_m cells wall initial', optional='outlet_wall friction'
    )
    with value.context():
        grid = UniformGrid(fields['length_m'].number(), fields['cells'].integer())
        wall = _wall(fields['wall'], density)
        operator = (
            _taper(grid, wall, _wall(fields['outlet_wall'], density))
            if 'outlet_wall' in fields
            else ElasticFiniteVolume(grid, wall)
        )
        friction = _friction(fields['friction']) if 'friction' in fields else None
        vessel = NetworkVessel(operator, fields['inlet'].text(), fields['outlet'].text(), friction)
        initial = _initial_cells(fields['initial'], operator)
    with fields['initial'].context():
        maximum_signal_speed(operator, initial, start_time)
    return vessel, initial


def _activation(value: Value) -> DoubleHillActivation:
    fields = value.record('period_s rise_time_s decay_time_s rise_exponent decay_exponent')
    with value.context():
        return DoubleHillActivation(
            period=fields['period_s'].number(),
            rise_time=fields['rise_time_s'].number(),
            decay_time=fields['decay_time_s'].number(),
            rise_exponent=fields['rise_exponent'].number(),
            decay_exponent=fields['decay_exponent'].number(),
        )


def _ventricle(value: Value) -> LeftVentricle:
    fields = value.record(
        'activation end_systolic_elastance_pa_per_m3 systolic_volume_intercept_m3 '
        'passive_pressure_scale_pa passive_stiffness_per_m3'
    )
    with value.context():
        return LeftVentricle(
            activation=_activation(fields['activation']),
            end_systolic_elastance=fields['end_systolic_elastance_pa_per_m3'].number(),
            dead_volume=fields['systolic_volume_intercept_m3'].number(),
            passive_pressure_scale=fields['passive_pressure_scale_pa'].number(),
            passive_stiffness=fields['passive_stiffness_per_m3'].number(),
        )


def _valve(value: Value, density: float) -> IdealValve | MynardValve:
    with value.context():
        if value.field('kind').choice(_ValveKind) is _ValveKind.IDEAL:
            fields = value.record('kind resistance_pa_s_per_m3')
            return IdealValve(fields['resistance_pa_s_per_m3'].number())
        fields = value.record(
            'kind minimum_area_m2 maximum_area_m2 effective_length_m '
            'opening_rate_per_pa_s closing_rate_per_pa_s'
        )
        return MynardValve(
            minimum_area=fields['minimum_area_m2'].number(),
            maximum_area=fields['maximum_area_m2'].number(),
            effective_length=fields['effective_length_m'].number(),
            density=density,
            opening_rate=fields['opening_rate_per_pa_s'].number(),
            closing_rate=fields['closing_rate_per_pa_s'].number(),
        )


def _valve_state(value: Value) -> ValveState:
    fields = value.record('opening flow_m3_per_s')
    with value.context():
        return ValveState(fields['opening'].number(), fields['flow_m3_per_s'].number())


def _root(value: Value, density: float) -> tuple[VentricularInlet, VentricularInletState]:
    fields = value.record('kind ventricle mitral_valve aortic_valve atrial_pressure_pa initial')
    inlet = VentricularInlet(
        ventricle=_ventricle(fields['ventricle']),
        mitral_valve=_valve(fields['mitral_valve'], density),
        aortic_valve=_valve(fields['aortic_valve'], density),
        atrial_pressure=fields['atrial_pressure_pa'].signal(),
    )
    initial = fields['initial']
    state = initial.record('volume_m3 mitral aortic')
    with initial.context():
        return inlet, VentricularInletState(
            state['volume_m3'].number(),
            _valve_state(state['mitral']),
            _valve_state(state['aortic']),
        )


def _node(value: Value, density: float) -> tuple[NetworkNode, float | VentricularInletState | None]:
    kind = value.field('kind').choice(_NodeKind)
    with value.context():
        match kind:
            case _NodeKind.PRESCRIBED_FLOW:
                fields = value.record('kind flow_m3_per_s')
                return NetworkInlet(fields['flow_m3_per_s'].signal()), None
            case _NodeKind.VENTRICULAR_INLET:
                return _root(value, density)
            case _NodeKind.LOSSLESS_JUNCTION:
                value.record('kind')
                return NetworkJunction(lossless_junction_fluxes), None
            case _NodeKind.TERMINAL_IMPEDANCE:
                fields = value.record(
                    'kind impedance_pa_s_per_m3 reference_pressure_pa reference_flow_m3_per_s'
                )
                return TerminalImpedance(
                    fields['impedance_pa_s_per_m3'].number(),
                    fields['reference_pressure_pa'].number(),
                    fields['reference_flow_m3_per_s'].number(),
                ), None
            case _NodeKind.WINDKESSEL:
                fields = value.record(
                    'kind proximal_resistance_pa_s_per_m3 distal_resistance_pa_s_per_m3 '
                    'compliance_m3_per_pa distal_pressure_pa initial_capacitor_pressure_pa'
                )
                return WindkesselOutlet(
                    fields['proximal_resistance_pa_s_per_m3'].number(),
                    fields['distal_resistance_pa_s_per_m3'].number(),
                    fields['compliance_m3_per_pa'].number(),
                    fields['distal_pressure_pa'].number(),
                ), fields['initial_capacitor_pressure_pa'].number()


def _named(value: Value) -> dict[str, Value]:
    fields = value.record()
    if any(not name.strip() for name in fields):
        value.fail('identifiers must be non-empty strings')
    return dict(sorted(fields.items()))


def _probe(value: Value, vessels: Mapping[str, NetworkVessel]) -> Probe:
    fields = value.record('vessel position_m')
    vessel = fields['vessel'].text()
    if vessel not in vessels:
        fields['vessel'].fail(f'unknown vessel {vessel!r}')
    position = fields['position_m'].number()
    if not 0 <= position <= vessels[vessel].operator.grid.length:
        fields['position_m'].fail(f'position must lie on vessel {vessel!r}')
    return Probe(vessel, position)


def _parse(root: Value) -> NetworkCase:
    version = root.field('schema_version')
    if version.integer() != _SCHEMA_VERSION:
        version.fail(f'unsupported case version {version.data!r}; expected {_SCHEMA_VERSION}')
    fields = root.record('schema_version density_kg_per_m3 simulation vessels nodes probes')
    simulation = fields['simulation']
    controls = simulation.record('start_time_s end_time_s cfl')
    start, end = controls['start_time_s'].number(), controls['end_time_s'].number()
    with simulation.context():
        require_time_interval(start, end)
    density = fields['density_kg_per_m3'].number()
    if density <= 0:
        fields['density_kg_per_m3'].fail('density must be positive')

    vessels, initial = {}, {}
    for name, value in _named(fields['vessels']).items():
        vessels[name], initial[name] = _vessel(value, density, start)
    nodes, capacitors, ventricles = {}, {}, {}
    for name, value in _named(fields['nodes']).items():
        node, state = _node(value, density)
        nodes[name] = node
        if isinstance(state, VentricularInletState):
            ventricles[name] = state
        elif state is not None:
            capacitors[name] = state
    with root.context():
        solver = ElasticNetworkSolver(vessels, nodes, cfl=controls['cfl'].number())
    probes = {name: _probe(value, vessels) for name, value in _named(fields['probes']).items()}
    return NetworkCase(
        solver,
        NetworkSnapshot(start, initial, capacitors, ventricles),
        end,
        MappingProxyType(probes),
    )


def load_case(path: str | Path) -> NetworkCase:
    """Load and validate a UTF-8 JSON network case from a file."""
    source = Path(path)
    try:
        document = json.loads(source.read_text(encoding='utf-8'), object_pairs_hook=unique_object)
        return _parse(Value(document))
    except (CaseFormatError, UnicodeError, json.JSONDecodeError) as error:
        msg = f'{source}: {error}'
        raise CaseFormatError(msg) from error

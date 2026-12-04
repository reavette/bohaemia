"""Build a Python solver and its initial state from a versioned case."""

from bisect import bisect_right
from dataclasses import dataclass
from math import sqrt
from pathlib import Path
from types import MappingProxyType
from typing import TYPE_CHECKING, cast

from bohaemia._periodic import phase_time
from bohaemia.boundary_conditions import (
    NetworkInlet,
    NetworkJunction,
    TerminalImpedance,
    VentricularInlet,
    VentricularInletState,
    WindkesselOutlet,
    lossless_junction_fluxes,
)
from bohaemia.boundary_conditions.junctions import (
    static_pressure_junction_fluxes,
    static_pressure_junction_states,
)
from bohaemia.case._json import CaseFormatError, read_json, validate_document, validation_context
from bohaemia.case._schema import (
    CaseInput,
    IdealValveInput,
    ImpedanceInput,
    JunctionInput,
    PeriodicSignal,
    PrescribedInput,
    PressureInitial,
    ReymondElasticWallInput,
    ReymondVentricularInput,
    SquareRootWallInput,
    VentricularInput,
    WindkesselInput,
)
from bohaemia.discretisation import ElasticFiniteVolume, TaperedElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._quadratic import THIRD_ORDER, constant_pressure_areas
from bohaemia.discretisation._runge_kutta import TimeKnots
from bohaemia.discretisation._stepping import maximum_signal_speed, require_time_interval
from bohaemia.heart import DoubleHillActivation, IdealValve, LeftVentricle, MynardValve, ValveState
from bohaemia.heart.reymond import ReymondVentricle
from bohaemia.network import ElasticNetworkSolver, NetworkSnapshot, NetworkVessel
from bohaemia.vessel import (
    ExponentialWaveSpeedWallLaw,
    FluidFriction,
    SquareRootWallLaw,
    VesselState,
)
from bohaemia.vessel.reymond import ReymondWall
from bohaemia.vessel.wall import ReymondElasticWallLaw

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Mapping, Sequence

    from bohaemia.case._schema import (
        CellInitial,
        NodeInput,
        ProbeInput,
        Signal,
        ValveInitial,
        ValveInput,
        VesselInput,
        WallInput,
    )
    from bohaemia.discretisation.finite_volume import ElasticOperator
    from bohaemia.network import NetworkNode, NetworkStep
    from bohaemia.vessel import WallLaw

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

    def solve(
        self,
        *,
        on_step: Callable[[NetworkStep], None] | None = None,
        time_stops: Sequence[float] = (),
    ) -> Iterator[NetworkSnapshot]:
        """Yield the initial snapshot and each accepted solver step."""
        return self.solver.solve(
            self.initial.states,
            start_time=self.initial.time,
            end_time=self.end_time,
            initial_capacitor_pressures=self.initial.capacitor_pressures,
            initial_ventricular_states=self.initial.ventricular_states,
            initial_wall_histories=self.initial.wall_histories or None,
            on_step=on_step,
            time_stops=time_stops,
        )


def _signal(value: Signal) -> Callable[[float], float]:
    if isinstance(value, PeriodicSignal):
        waveform = _signal(value.knots)
        return lambda time: waveform(phase_time(time, value.period_s))
    if not isinstance(value, list):
        constant = float(value)
        return lambda _: constant
    times, values = zip(*value, strict=True)

    def interpolate(time: float) -> float:
        right = bisect_right(times, time)
        if right == 0:
            return values[0]
        if right == len(times):
            return values[-1]
        left = right - 1
        weight = (time - times[left]) / (times[right] - times[left])
        return (1 - weight) * values[left] + weight * values[right]

    return interpolate


def _knots(value: Signal) -> TimeKnots | None:
    if isinstance(value, PeriodicSignal):
        return TimeKnots(tuple(time for time, _ in value.knots[:-1]), value.period_s)
    if isinstance(value, list):
        return TimeKnots(tuple(time for time, _ in value))
    return None


def _wall(value: WallInput, density: float, location: str) -> WallLaw:
    with validation_context(location):
        if isinstance(value, ReymondElasticWallInput):
            return ReymondElasticWallLaw(
                ReymondWall(
                    value.reference_area_m2,
                    value.reference_pressure_pa,
                    value.reference_distensibility_per_pa,
                    density,
                    creep_coefficient=value.creep_coefficient,
                ),
                value.external_pressure_pa,
            )
        reference = (
            value.reference_area_m2,
            value.reference_pressure_pa,
            value.reference_wave_speed_m_per_s,
            density,
        )
        if isinstance(value, SquareRootWallInput):
            return SquareRootWallLaw(*reference)
        return ExponentialWaveSpeedWallLaw(*reference, value.alpha, value.gamma_pa_s_per_m)


def _taper(grid: UniformGrid, inlet: WallLaw, outlet: WallLaw) -> TaperedElasticFiniteVolume:
    if type(inlet) is not type(outlet):
        msg = 'wall and outlet_wall must use the same constitutive law'
        raise ValueError(msg)

    def wall_at(position: float) -> WallLaw:
        fraction = position / grid.length
        complement = 1 - fraction
        if isinstance(inlet, ReymondElasticWallLaw) and isinstance(outlet, ReymondElasticWallLaw):
            root_area = complement * sqrt(inlet.reference_area) + fraction * sqrt(
                outlet.reference_area
            )
            return ReymondElasticWallLaw(
                ReymondWall(
                    root_area**2,
                    complement * inlet.material.reference_pressure
                    + fraction * outlet.material.reference_pressure,
                    complement * inlet.material.reference_distensibility
                    + fraction * outlet.material.reference_distensibility,
                    inlet.density,
                    creep_coefficient=complement * inlet.material.creep_coefficient
                    + fraction * outlet.material.creep_coefficient,
                ),
                complement * inlet.external_pressure + fraction * outlet.external_pressure,
            )
        reference = (
            complement * inlet.reference_area + fraction * outlet.reference_area,
            complement * inlet.reference_pressure + fraction * outlet.reference_pressure,
            complement * inlet.reference_wave_speed + fraction * outlet.reference_wave_speed,
            inlet.density,
        )
        if isinstance(inlet, ExponentialWaveSpeedWallLaw) and isinstance(
            outlet, ExponentialWaveSpeedWallLaw
        ):
            alpha = complement * inlet.alpha + fraction * outlet.alpha
            gamma = complement * inlet.gamma + fraction * outlet.gamma
            return ExponentialWaveSpeedWallLaw(*reference, alpha, gamma)
        return SquareRootWallLaw(*reference)

    return TaperedElasticFiniteVolume(grid, wall_at)


def _vessel(
    value: VesselInput,
    density: float,
    start: float,
    location: str,
    *,
    quadratic: bool,
) -> tuple[NetworkVessel, tuple[VesselState, ...]]:
    wall = _wall(value.wall, density, f'{location}.wall')
    with validation_context(location):
        grid = UniformGrid(value.length_m, value.cells)
        operator = (
            _taper(grid, wall, _wall(value.outlet_wall, density, f'{location}.outlet_wall'))
            if value.outlet_wall is not None
            else ElasticFiniteVolume(grid, wall)
        )
        friction = value.friction
        drag = (
            FluidFriction(friction.dynamic_viscosity_pa_s, friction.profile_exponent)
            if friction is not None
            else None
        )
        vessel = NetworkVessel(operator, value.inlet, value.outlet, drag)
    with validation_context(f'{location}.initial'):
        initial = _initial_cells(value.initial, operator, quadratic=quadratic)
        maximum_signal_speed(operator, initial, start)
    return vessel, initial


def _initial_cells(
    value: PressureInitial | list[CellInitial],
    operator: ElasticOperator,
    *,
    quadratic: bool,
) -> tuple[VesselState, ...]:
    if isinstance(value, PressureInitial):
        if quadratic and isinstance(operator, TaperedElasticFiniteVolume):
            areas = constant_pressure_areas(operator, value.pressure_pa)
            return tuple(VesselState(area, value.flow_m3_per_s) for area in areas)
        walls = (
            operator.cell_walls
            if isinstance(operator, TaperedElasticFiniteVolume)
            else (operator.wall,) * operator.grid.cell_count
        )
        return tuple(
            VesselState(wall.area(value.pressure_pa), value.flow_m3_per_s) for wall in walls
        )
    if len(value) != operator.grid.cell_count:
        msg = 'expected one initial state per grid cell'
        raise ValueError(msg)
    return tuple(VesselState(cell.area_m2, cell.flow_m3_per_s) for cell in value)


def _valve(value: ValveInput, density: float) -> IdealValve | MynardValve:
    if isinstance(value, IdealValveInput):
        return IdealValve(value.resistance_pa_s_per_m3)
    return MynardValve(
        value.minimum_area_m2,
        value.maximum_area_m2,
        value.effective_length_m,
        density,
        value.opening_rate_per_pa_s,
        value.closing_rate_per_pa_s,
    )


def _valve_state(value: ValveInitial) -> ValveState:
    return ValveState(value.opening, value.flow_m3_per_s)


def _root(
    value: VentricularInput, density: float
) -> tuple[VentricularInlet, VentricularInletState]:
    chamber = value.ventricle
    timing = chamber.activation
    activation = DoubleHillActivation(
        timing.period_s,
        timing.rise_time_s,
        timing.decay_time_s,
        timing.rise_exponent,
        timing.decay_exponent,
    )
    ventricle = LeftVentricle(
        activation,
        chamber.end_systolic_elastance_pa_per_m3,
        chamber.systolic_volume_intercept_m3,
        chamber.passive_pressure_scale_pa,
        chamber.passive_stiffness_per_m3,
    )
    inlet = VentricularInlet(
        ventricle,
        _valve(value.mitral_valve, density),
        _valve(value.aortic_valve, density),
        _signal(value.atrial_pressure_pa),
        _knots(value.atrial_pressure_pa),
    )
    state = value.initial
    return inlet, VentricularInletState(
        state.volume_m3,
        _valve_state(state.mitral),
        _valve_state(state.aortic),
    )


def _node(
    value: NodeInput, density: float
) -> tuple[NetworkNode, float | VentricularInletState | None]:
    match value:
        case PrescribedInput():
            return NetworkInlet(_signal(value.flow_m3_per_s), _knots(value.flow_m3_per_s)), None
        case VentricularInput():
            return _root(value, density)
        case ReymondVentricularInput():
            model = ReymondVentricle(
                _signal(value.elastance_pa_per_m3),
                value.dead_volume_m3,
                value.filling_pressure_pa,
                value.filling_resistance_pa_s_per_m3,
                value.resistance_coefficient_s_per_m3,
            )
            return VentricularInlet(
                model,
                IdealValve(model.filling_resistance),
                None,
                _signal(model.filling_pressure),
                elastance_knots=_knots(value.elastance_pa_per_m3),
            ), VentricularInletState(value.initial_volume_m3)
        case JunctionInput():
            junction = (
                NetworkJunction(static_pressure_junction_fluxes, static_pressure_junction_states)
                if value.kind == 'static_pressure_junction'
                else NetworkJunction(lossless_junction_fluxes)
            )
            return junction, None
        case ImpedanceInput():
            return TerminalImpedance(
                value.impedance_pa_s_per_m3,
                value.reference_pressure_pa,
                value.reference_flow_m3_per_s,
            ), None
        case WindkesselInput():
            return WindkesselOutlet(
                value.proximal_resistance_pa_s_per_m3,
                value.distal_resistance_pa_s_per_m3,
                value.compliance_m3_per_pa,
                value.distal_pressure_pa,
            ), value.initial_capacitor_pressure_pa


def _probe(value: ProbeInput, vessels: Mapping[str, NetworkVessel], location: str) -> Probe:
    vessel = value.vessel
    if vessel not in vessels:
        msg = f'{location}.vessel: unknown vessel {vessel!r}'
        raise CaseFormatError(msg)
    if not 0 <= value.position_m <= vessels[vessel].operator.grid.length:
        msg = f'{location}.position_m: position must lie on vessel {vessel!r}'
        raise CaseFormatError(msg)
    return Probe(vessel, value.position_m)


def _assemble(case: CaseInput) -> NetworkCase:
    controls = case.simulation
    start, end = controls.start_time_s, controls.end_time_s
    with validation_context('$.simulation'):
        require_time_interval(start, end)
    density = case.density_kg_per_m3

    vessels, initial = {}, {}
    for name, value in sorted(case.vessels.items()):
        vessels[name], initial[name] = _vessel(
            value,
            density,
            start,
            f'$.vessels.{name}',
            quadratic=controls.accuracy_order == THIRD_ORDER,
        )
    nodes, capacitors, ventricles = {}, {}, {}
    for name, value in sorted(case.nodes.items()):
        with validation_context(f'$.nodes.{name}'):
            node, state = _node(value, density)
        nodes[name] = node
        if isinstance(state, VentricularInletState):
            ventricles[name] = state
        elif state is not None:
            capacitors[name] = state
    with validation_context('$.simulation'):
        solver = ElasticNetworkSolver(
            vessels, nodes, cfl=controls.cfl, accuracy_order=controls.accuracy_order
        )
    probes = {
        name: _probe(value, vessels, f'$.probes.{name}')
        for name, value in sorted(case.probes.items())
    }
    return NetworkCase(
        solver,
        NetworkSnapshot(start, initial, capacitors, ventricles),
        end,
        MappingProxyType(probes),
    )


def load_case(path: str | Path) -> NetworkCase:
    """Load and validate a UTF-8 JSON network case from a file."""
    source = Path(path)
    data = read_json(source)
    if isinstance(data, dict) and 'schema_version' in data:
        version = cast('dict[str, object]', data)['schema_version']
        if isinstance(version, bool) or not isinstance(version, int):
            msg = f'{source}: $.schema_version: expected an integer'
            raise CaseFormatError(msg)
        if version != _SCHEMA_VERSION:
            msg = (
                f'{source}: $.schema_version: unsupported case version {version!r}'
                f'; expected {_SCHEMA_VERSION}'
            )
            raise CaseFormatError(msg)
    case = validate_document(CaseInput, data, source)
    with validation_context(str(source)):
        return _assemble(case)

"""Oriented elastic vessels advanced on a common time grid."""

from dataclasses import dataclass, field, replace
from itertools import pairwise
from math import fsum, inf, nextafter
from types import MappingProxyType
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.boundary_conditions import (
    JunctionEndpoint,
    NetworkInlet,
    NetworkJunction,
    TerminalImpedance,
    VentricularInlet,
    VentricularInletState,
    WindkesselOutlet,
    prescribed_inlet_state,
)
from bohaemia.discretisation import BoundaryFluxes
from bohaemia.discretisation._quadratic import THIRD_ORDER, QuadraticFiniteVolume
from bohaemia.discretisation._reymond_memory import ReymondMemory
from bohaemia.discretisation._runge_kutta import (
    ARK3,
    SSPRK3,
    ExplicitStepLimitError,
    TimeKnots,
    accept_step,
)
from bohaemia.discretisation._runge_kutta import (
    step as runge_kutta_step,
)
from bohaemia.discretisation._stepping import (
    advance_cells,
    maximum_signal_speed,
    next_time,
    predict_cells,
    require_cfl,
    require_time_interval,
)
from bohaemia.discretisation._viscous import ViscousDiffusion
from bohaemia.discretisation.finite_volume import ConservedPair
from bohaemia.heart.valves import (
    VALVE_EVENT_OPENING_FRACTION,
    MynardValve,
    ValveRates,
    predict_valve,
    stiff_valve_state,
)
from bohaemia.vessel import VesselEnd, VesselState
from bohaemia.vessel.reymond import HolensteinHistory

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
    from typing import Literal

    from bohaemia.boundary_conditions.ventricular_inlet import VentricularStage
    from bohaemia.discretisation._quadratic import ReconstructedCell
    from bohaemia.discretisation._reymond_memory import History, HistoryRates
    from bohaemia.discretisation.finite_volume import ElasticFiniteVolume, ElasticOperator
    from bohaemia.heart.reymond import CoronaryDrive
    from bohaemia.heart.valves import CardiacValve, ValveStage
    from bohaemia.vessel import FluidFriction
    from bohaemia.vessel.wall import WallLaw
    from bohaemia.vessel.womersley import WomersleyForcing


@dataclass(frozen=True, slots=True)
class NetworkVessel:
    """Discretised vessel oriented from inlet to outlet, with optional distributed friction."""

    operator: ElasticOperator
    inlet: str
    outlet: str
    friction: FluidFriction | None = None
    pulsatile_forcing: WomersleyForcing | None = None
    coronary_drive: CoronaryDrive | None = None

    def __post_init__(self) -> None:
        """Check that any supplied phase forcing covers the vessel grid."""
        forcing = self.pulsatile_forcing
        if forcing is not None and len(forcing.cell_force) != self.operator.grid.cell_count:
            msg = 'pulsatile wall forcing requires one series per cell in the vessel'
            raise ValueError(msg)
        if forcing is not None and forcing.add_current_drag and self.friction is None:
            msg = 'a pulsatile wall force correction requires a current friction law'
            raise ValueError(msg)


type NetworkNode = (
    NetworkInlet | VentricularInlet | TerminalImpedance | WindkesselOutlet | NetworkJunction
)
type _Connection = tuple[str, VesselEnd]
_MIN_JUNCTION_ENDPOINTS = 2


@dataclass(frozen=True, slots=True)
class NetworkSnapshot:
    """Vessel, wall and lumped states at one time, with capacitor volume in pressure units."""

    time: float
    states: Mapping[str, tuple[VesselState, ...]]
    capacitor_pressures: Mapping[str, float] = field(default_factory=dict)
    ventricular_states: Mapping[str, VentricularInletState] = field(default_factory=dict)
    wall_histories: Mapping[str, History] = field(default_factory=dict)

    def __post_init__(self) -> None:
        """Store the state mappings as read-only."""
        object.__setattr__(self, 'states', MappingProxyType(dict(self.states)))
        object.__setattr__(
            self, 'capacitor_pressures', MappingProxyType(dict(self.capacitor_pressures))
        )
        object.__setattr__(
            self, 'ventricular_states', MappingProxyType(dict(self.ventricular_states))
        )
        object.__setattr__(self, 'wall_histories', MappingProxyType(dict(self.wall_histories)))


class ValveTransition(NamedTuple):
    """Time and direction of an accepted opening or closing event."""

    time: float
    opens: bool


class VentricularValveEvents(NamedTuple):
    """Valve transitions located at either end of an accepted step."""

    mitral: ValveTransition | None
    aortic: ValveTransition | None


@dataclass(frozen=True, slots=True)
class NetworkStep:
    """Accepted step, interval-average fluxes and resolved boundary states.

    For the Runge-Kutta scheme the boundary states belong to the first stage.
    Valve events carry the switch times located during integration.
    Windkessel distal flows are interval averages like the other fluxes.
    """

    before: NetworkSnapshot
    after: NetworkSnapshot
    boundary_fluxes: Mapping[str, BoundaryFluxes]
    boundary_states: Mapping[_Connection, JunctionEndpoint]
    ventricular_fluxes: Mapping[str, tuple[float, float]] = field(default_factory=dict)
    valve_events: Mapping[str, VentricularValveEvents] = field(default_factory=dict)
    windkessel_distal_flows: Mapping[str, float] = field(default_factory=dict)


class _HeartRates(NamedTuple):
    volume: float = 0.0
    mitral: ValveRates = ValveRates()
    aortic: ValveRates = ValveRates()


@dataclass(slots=True)
class _NetworkRates:
    cells: dict[str, tuple[ConservedPair, ...]]
    pressures: dict[str, float]
    hearts: dict[str, _HeartRates]
    histories: dict[str, HistoryRates] = field(default_factory=dict)


class _VesselReconstruction(NamedTuple):
    operator: QuadraticFiniteVolume
    cells: tuple[ReconstructedCell, ...]
    wall_force: tuple[float, ...] | None = None


class VesselPhaseProfile(NamedTuple):
    """Third-order vessel traces at faces and both Gauss points in each cell."""

    faces: tuple[VesselState, ...]
    cells: tuple[tuple[VesselState, VesselState], ...]
    pressures: tuple[float, ...]


class _StageBoundary(NamedTuple):
    fluxes: dict[str, BoundaryFluxes]
    states: dict[_Connection, JunctionEndpoint]
    hearts: dict[str, VentricularStage]
    windkessel_distal_flows: dict[str, float]


@dataclass(slots=True)
class _BoundaryResult:
    fluxes: dict[str, BoundaryFluxes]
    next_capacitor_pressures: dict[str, float]
    capacitor_pressure_rates: dict[str, float]
    next_ventricular_states: dict[str, VentricularInletState]


class _CoupledTrial(NamedTuple):
    state: NetworkSnapshot
    timestep_limit: float
    stages: tuple[tuple[float, _StageBoundary], ...]
    valves: dict[str, VentricularStage]


class _ElasticTrial(NamedTuple):
    state: NetworkSnapshot
    timestep_limit: float
    stage_fluxes: tuple[dict[str, BoundaryFluxes], ...]
    boundary_states: dict[_Connection, JunctionEndpoint] | None
    distal_flows: tuple[dict[str, float], ...]


def _endpoints_label(connections: Sequence[_Connection]) -> str:
    return ', '.join(f'vessel {name!r} {end.value}' for name, end in connections)


def _validate_node(name: str, node: NetworkNode, connections: Sequence[_Connection]) -> None:
    if not connections:
        msg = f'node {name!r} has no vessel endpoints'
        raise ValueError(msg)
    attached = _endpoints_label(connections)
    if isinstance(node, NetworkJunction):
        if len(connections) < _MIN_JUNCTION_ENDPOINTS:
            msg = f'junction {name!r} requires at least two endpoints, got {attached}'
            raise ValueError(msg)
        return
    if isinstance(node, (NetworkInlet, VentricularInlet)):
        required_end = VesselEnd.INLET
    elif isinstance(node, (TerminalImpedance, WindkesselOutlet)):
        required_end = VesselEnd.OUTLET
    else:
        msg = f'node {name!r} has an unsupported type for {attached}'
        raise TypeError(msg)
    if len(connections) != 1 or connections[0][1] is not required_end:
        msg = (
            f'{required_end.value} node {name!r} requires one {required_end.value}, got {attached}'
        )
        raise ValueError(msg)


def _node_fluxes(
    node: NetworkInlet | TerminalImpedance | NetworkJunction,
    time: float,
    endpoints: Mapping[str, JunctionEndpoint],
    boundary_states: dict[_Connection, JunctionEndpoint] | None,
) -> Mapping[str, ConservedPair]:
    if isinstance(node, NetworkJunction):
        if boundary_states is not None and node.states is not None:
            states = node.states(endpoints)
            for name, endpoint in endpoints.items():
                boundary_states[name, endpoint.end] = replace(endpoint, state=states[name])
            return {
                name: endpoint.operator.physical_flux(states[name])
                for name, endpoint in endpoints.items()
            }
        fluxes = dict(node.fluxes(time, endpoints))
        if fluxes.keys() != endpoints.keys():
            msg = f'expected fluxes for {sorted(endpoints)}, got {sorted(fluxes)}'
            raise ValueError(msg)
        return fluxes

    ((name, endpoint),) = endpoints.items()
    wall = endpoint.operator.wall
    if isinstance(node, NetworkInlet):
        state = prescribed_inlet_state(wall, endpoint.state, flow=node.flow(time))
    else:
        state = node.state(wall, endpoint.state)
    if boundary_states is not None:
        boundary_states[name, endpoint.end] = JunctionEndpoint(
            endpoint.end, endpoint.operator, state
        )
    return {name: endpoint.operator.physical_flux(state)}


@dataclass(frozen=True, slots=True)
class ElasticNetworkSolver:
    """Advance a network on a shared CFL-controlled time grid."""

    vessels: Mapping[str, NetworkVessel]
    nodes: Mapping[str, NetworkNode]
    cfl: float = 0.5
    accuracy_order: Literal[1, 3] = THIRD_ORDER
    _connections: Mapping[str, tuple[_Connection, ...]] = field(
        init=False, repr=False, compare=False
    )
    _quadratic: Mapping[str, QuadraticFiniteVolume] = field(init=False, repr=False, compare=False)
    _capacitor_timestep_limit: float = field(init=False, repr=False, compare=False)
    _diffusion: Mapping[str, ViscousDiffusion] = field(init=False, repr=False, compare=False)
    _memory: Mapping[str, ReymondMemory] = field(init=False, repr=False, compare=False)
    _coronary_loads: Mapping[str, CoronaryDrive] = field(init=False, repr=False, compare=False)
    _hearts: Mapping[str, VentricularInlet] = field(init=False, repr=False, compare=False)
    _breakpoints: tuple[TimeKnots, ...] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        """Validate and index the vessel endpoints by node."""
        require_cfl(self.cfl)
        vessels = dict(self.vessels)
        nodes = dict(self.nodes)
        if not vessels:
            msg = 'the network must contain at least one vessel'
            raise ValueError(msg)

        connections: dict[str, list[_Connection]] = {name: [] for name in nodes}
        for name, vessel in vessels.items():
            if vessel.inlet == vessel.outlet:
                msg = f'vessel {name!r} has both endpoints on node {vessel.inlet!r}'
                raise ValueError(msg)
            for end, node in ((VesselEnd.INLET, vessel.inlet), (VesselEnd.OUTLET, vessel.outlet)):
                if node not in connections:
                    msg = f'vessel {name!r} {end.value} refers to unknown node {node!r}'
                    raise ValueError(msg)
                connections[node].append((name, end))

        for name, node in nodes.items():
            _validate_node(name, node, connections[name])

        if type(self.accuracy_order) is not int or self.accuracy_order not in (1, THIRD_ORDER):
            msg = 'accuracy_order must be 1 or 3'
            raise ValueError(msg)
        quadratic, capacitor_limit = self._prepare_quadratic(vessels, nodes)
        memory = {
            name: operator
            for name, vessel in vessels.items()
            if (operator := ReymondMemory.for_vessel(vessel.operator)) is not None
        }
        if not quadratic and (
            memory or any(vessel.pulsatile_forcing for vessel in vessels.values())
        ):
            msg = 'Reymond wall memory and pulsatile forcing require third-order integration'
            raise ValueError(msg)
        object.__setattr__(self, '_memory', MappingProxyType(memory))
        coronary_loads = _coronary_loads(vessels, nodes, memory)
        object.__setattr__(self, '_coronary_loads', coronary_loads)
        capacitor_limit *= min(
            (
                1 - drive.modulation.compliance_fraction * drive.modulation.ventricular_scale
                for drive in coronary_loads.values()
            ),
            default=1.0,
        )
        object.__setattr__(self, 'vessels', MappingProxyType(vessels))
        object.__setattr__(self, 'nodes', MappingProxyType(nodes))
        object.__setattr__(self, '_quadratic', MappingProxyType(quadratic))
        object.__setattr__(
            self,
            '_diffusion',
            MappingProxyType(
                {
                    name: ViscousDiffusion(vessels[name].operator)
                    for name in quadratic
                    if ViscousDiffusion.enabled(vessels[name].operator)
                }
            ),
        )
        object.__setattr__(
            self,
            '_hearts',
            MappingProxyType(
                {name: node for name, node in nodes.items() if isinstance(node, VentricularInlet)}
            ),
        )
        object.__setattr__(
            self, '_breakpoints', _known_breakpoints(nodes.values()) if quadratic else ()
        )
        object.__setattr__(self, '_capacitor_timestep_limit', self.cfl * capacitor_limit)
        object.__setattr__(
            self,
            '_connections',
            MappingProxyType({name: tuple(ends) for name, ends in connections.items()}),
        )

    def _prepare_quadratic(
        self, vessels: Mapping[str, NetworkVessel], nodes: Mapping[str, NetworkNode]
    ) -> tuple[dict[str, QuadraticFiniteVolume], float]:
        if self.accuracy_order == 1:
            return {}, inf

        capacitor_limit = inf
        for node in nodes.values():
            if isinstance(node, WindkesselOutlet):
                low, high = sorted((node.proximal_resistance, node.distal_resistance))
                capacitor_limit = min(capacitor_limit, low / (1 + low / high) * node.compliance)
        quadratic = {}
        for name, vessel in vessels.items():
            try:
                quadratic[name] = QuadraticFiniteVolume(vessel.operator)
            except ValueError as error:
                msg = f'vessel {name!r}: {error}'
                raise ValueError(msg) from error
        return quadratic, capacitor_limit

    def solve(  # noqa: PLR0913 - the step observer preserves the existing solver interface.
        self,
        initial_states: Mapping[str, Sequence[VesselState]],
        *,
        end_time: float,
        start_time: float = 0.0,
        initial_capacitor_pressures: Mapping[str, float] | None = None,
        initial_ventricular_states: Mapping[str, VentricularInletState] | None = None,
        initial_wall_histories: Mapping[str, History] | None = None,
        on_step: Callable[[NetworkStep], None] | None = None,
        time_stops: Sequence[float] = (),
    ) -> Iterator[NetworkSnapshot]:
        """Yield the initial network and each accepted step through the end time.

        Capacitor pressures in Pa default to the corresponding distal pressures. A supplied
        mapping must contain one value for each Windkessel node, keyed by node name.
        Initialise each ventricular inlet by node name with its volume and valve states.
        Resume Holenstein modes from a snapshot or initialise them at the reference area.
        When supplied, call on_step with the accepted fluxes before yielding the new snapshot.
        Additional time stops inside the interval force an accepted step at those times.
        """
        require_time_interval(start_time, end_time)
        stops = (start_time, *time_stops, end_time)
        if time_stops and not all(before < after for before, after in pairwise(stops)):
            msg = 'time_stops must be strictly increasing inside the simulation interval'
            raise ValueError(msg)
        if initial_states.keys() != self.vessels.keys():
            msg = (
                f'expected initial states for {sorted(self.vessels)}, got {sorted(initial_states)}'
            )
            raise ValueError(msg)
        states = {name: tuple(initial_states[name]) for name in self.vessels}
        for name, vessel in self.vessels.items():
            if len(states[name]) != vessel.operator.grid.cell_count:
                msg = f'vessel {name!r} must have one initial state per grid cell'
                raise ValueError(msg)

        pressures = self._initial_capacitor_pressures(initial_capacitor_pressures)
        ventricle_nodes = {
            name for name, node in self.nodes.items() if isinstance(node, VentricularInlet)
        }
        ventricles = dict(initial_ventricular_states or {})
        if ventricles.keys() != ventricle_nodes:
            msg = (
                f'expected initial ventricular states for {sorted(ventricle_nodes)}, '
                f'got {sorted(ventricles)}'
            )
            raise ValueError(msg)
        histories = self._initial_wall_histories(initial_wall_histories)
        snapshot = NetworkSnapshot(start_time, states, pressures, ventricles, histories)
        timestep_limit = self._timestep_limit(snapshot)
        if self._quadratic and start_time < end_time:
            timestep_limit = min(
                timestep_limit, self._explicit_timestep_limit(self._reconstruct(snapshot))
            )
        yield snapshot

        advance = self._step
        if self._quadratic:
            advance = (
                self._coupled_step
                if self._diffusion or self._hearts or self._memory
                else self._rk_step
            )
        for target in stops[1:]:
            while snapshot.time < target:
                local_target = min(
                    (knot.next_after(snapshot.time) for knot in self._breakpoints),
                    default=target,
                )
                step_time = next_time(snapshot.time, min(target, local_target), timestep_limit)
                snapshot, timestep_limit = advance(snapshot, step_time, on_step)
                yield snapshot

    def _initial_wall_histories(self, initial: Mapping[str, History] | None) -> dict[str, History]:
        if initial is None:
            return {name: operator.initial_history() for name, operator in self._memory.items()}
        if initial.keys() != self._memory.keys() or any(
            len(history) != self.vessels[name].operator.grid.cell_count
            for name, history in initial.items()
        ):
            msg = 'expected one initial history per cell in every memory-dependent vessel'
            raise ValueError(msg)
        return dict(initial)

    def _initial_capacitor_pressures(self, initial: Mapping[str, float] | None) -> dict[str, float]:
        defaults = {
            name: node.distal_pressure
            for name, node in self.nodes.items()
            if isinstance(node, WindkesselOutlet)
        }
        if initial is None:
            return defaults
        if initial.keys() != defaults.keys():
            msg = (
                f'expected initial capacitor pressures for {sorted(defaults)}, '
                f'got {sorted(initial)}'
            )
            raise ValueError(msg)
        for name, pressure in initial.items():
            try:
                require_finite(initial_capacitor_pressure=pressure)
            except ValueError as error:
                msg = f'node {name!r}: {error}'
                raise ValueError(msg) from error
        return dict(initial)

    def _timestep_limit(self, snapshot: NetworkSnapshot) -> float:
        limit = self._capacitor_timestep_limit
        for name, vessel in self.vessels.items():
            operator = vessel.operator
            try:
                speed = maximum_signal_speed(operator, snapshot.states[name], snapshot.time)
            except ValueError as error:
                msg = f'vessel {name!r}: {error}'
                raise ValueError(msg) from error
            limit = min(limit, self.cfl * operator.grid.cell_width / speed)
        return limit

    def _trace(
        self,
        vessel: str,
        end: VesselEnd,
        snapshot: NetworkSnapshot,
        reconstructed: Mapping[str, _VesselReconstruction] | None,
    ) -> tuple[ElasticFiniteVolume, VesselState]:
        if reconstructed is not None:
            operator, cells, _ = reconstructed[vessel]
            return operator.endpoint(end, cells)
        states = snapshot.states[vessel]
        return self.vessels[vessel].operator.endpoint(
            end, states[0] if end is VesselEnd.INLET else states[-1]
        )

    def _step_boundaries(
        self,
        snapshot: NetworkSnapshot,
        timestep: float,
        boundary_states: dict[_Connection, JunctionEndpoint] | None,
        reconstructed: Mapping[str, _VesselReconstruction] | None = None,
        cardiac: Mapping[str, VentricularStage] | None = None,
    ) -> _BoundaryResult:
        fluxes: dict[_Connection, ConservedPair] = {}
        capacitor_pressures = {}
        pressure_rates = {}
        ventricular_states = {}
        for name, node in self.nodes.items():
            connections = self._connections[name]
            try:
                endpoints = MappingProxyType(
                    {
                        vessel: JunctionEndpoint(
                            end,
                            *self._trace(vessel, end, snapshot, reconstructed),
                        )
                        for vessel, end in connections
                    }
                )
                if isinstance(node, WindkesselOutlet):
                    ((vessel, endpoint),) = endpoints.items()
                    capacitor = snapshot.capacitor_pressures[name]
                    if reconstructed is None:
                        state, capacitor_pressures[name] = node.step(
                            endpoint.operator.wall,
                            endpoint.state,
                            capacitor_pressure=capacitor,
                            timestep=timestep,
                        )
                    else:
                        load, pressure = self.windkessel_state(name, capacitor, snapshot.time)
                        state = load.instantaneous_state(
                            endpoint.operator.wall, endpoint.state, capacitor_pressure=pressure
                        )
                        pressure_rates[name] = (
                            state.flow - load.distal_flow(pressure)
                        ) / node.compliance
                    resolved = {vessel: endpoint.operator.physical_flux(state)}
                    if boundary_states is not None:
                        boundary_states[vessel, endpoint.end] = JunctionEndpoint(
                            endpoint.end,
                            endpoint.operator,
                            state,
                        )
                elif isinstance(node, VentricularInlet):
                    ((vessel, endpoint),) = endpoints.items()
                    if cardiac is None:
                        state, ventricular_states[name] = node.step(
                            endpoint,
                            snapshot.ventricular_states[name],
                            time=snapshot.time,
                            timestep=timestep,
                        )
                    else:
                        state = cardiac[name].boundary
                    resolved = {vessel: endpoint.operator.physical_flux(state)}
                    if boundary_states is not None:
                        boundary_states[vessel, endpoint.end] = JunctionEndpoint(
                            endpoint.end, endpoint.operator, state
                        )
                else:
                    resolved = _node_fluxes(node, snapshot.time, endpoints, boundary_states)
            except ValueError as error:
                attached = _endpoints_label(connections)
                msg = f'node {name!r} ({attached}) at t={snapshot.time:g}: {error}'
                raise ValueError(msg) from error
            for vessel, end in connections:
                fluxes[vessel, end] = resolved[vessel]
        boundary_fluxes = {
            name: BoundaryFluxes(fluxes[name, VesselEnd.INLET], fluxes[name, VesselEnd.OUTLET])
            for name in self.vessels
        }
        return _BoundaryResult(
            boundary_fluxes, capacitor_pressures, pressure_rates, ventricular_states
        )

    def _step(
        self,
        snapshot: NetworkSnapshot,
        next_time: float,
        on_step: Callable[[NetworkStep], None] | None,
    ) -> tuple[NetworkSnapshot, float]:
        boundary_states: dict[_Connection, JunctionEndpoint] = {}
        boundaries = self._step_boundaries(
            snapshot,
            next_time - snapshot.time,
            boundary_states if on_step is not None else None,
        )
        fluxes = boundaries.fluxes
        updated = {}
        for name, vessel in self.vessels.items():
            try:
                updated[name] = advance_cells(
                    vessel.operator,
                    snapshot.states[name],
                    fluxes[name],
                    time_interval=(snapshot.time, next_time),
                    friction=vessel.friction,
                )
            except ValueError as error:
                msg = f'vessel {name!r}: {error}'
                raise ValueError(msg) from error
        after = NetworkSnapshot(
            next_time,
            updated,
            boundaries.next_capacitor_pressures,
            boundaries.next_ventricular_states,
        )
        if on_step is not None:
            distal_flows = {
                name: node.mean_distal_flow(
                    pressure,
                    fluxes[self._connections[name][0][0]].outlet.area,
                    next_time - snapshot.time,
                )
                for name, pressure in snapshot.capacitor_pressures.items()
                if isinstance(node := self.nodes[name], WindkesselOutlet)
            }
            on_step(
                NetworkStep(
                    snapshot,
                    after,
                    MappingProxyType(fluxes),
                    MappingProxyType(boundary_states),
                    windkessel_distal_flows=MappingProxyType(distal_flows),
                )
            )
        return after, self._timestep_limit(after)

    def _rk_step(
        self,
        before: NetworkSnapshot,
        end: float,
        on_step: Callable[[NetworkStep], None] | None,
    ) -> tuple[NetworkSnapshot, float]:
        """Advance the coupled network with three SSP Runge-Kutta stages."""
        trial = accept_step(
            before.time,
            end,
            lambda time: self._trial_elastic(before, time, record=on_step is not None),
            lambda _: (),
        )
        if on_step is not None and trial.boundary_states is not None:
            fluxes = {
                name: _average_fluxes(tuple(stage[name] for stage in trial.stage_fluxes))
                for name in self.vessels
            }
            distal_flows = _weighted_distal_flows(
                zip(SSPRK3.weights, trial.distal_flows, strict=True)
            )
            on_step(
                NetworkStep(
                    before,
                    trial.state,
                    MappingProxyType(fluxes),
                    MappingProxyType(trial.boundary_states),
                    windkessel_distal_flows=distal_flows,
                )
            )
        return trial.state, trial.timestep_limit

    def _trial_elastic(self, before: NetworkSnapshot, end: float, *, record: bool) -> _ElasticTrial:
        dt = end - before.time
        current = before
        boundary_states: dict[_Connection, JunctionEndpoint] | None = {} if record else None
        stage_fluxes = []
        distal_flows = []
        for weight, time in (
            (1.0, nextafter(end, before.time)),
            (0.25, before.time + dt / 2),
            (2 / 3, end),
        ):
            reconstructed = self._reconstruct(current)
            self._require_explicit_timestep(reconstructed, dt)
            boundaries = self._step_boundaries(
                current,
                dt,
                boundary_states if current is before else None,
                reconstructed,
            )
            fluxes = boundaries.fluxes
            if record:
                stage_fluxes.append(fluxes)
                distal_flows.append(self._distal_flows(current))
            states = {}
            for name in self.vessels:
                try:
                    operator, cells, wall_force = reconstructed[name]
                    rates = operator.residual(
                        cells, fluxes[name], self._stage_friction(name, wall_force), wall_force
                    )
                    states[name] = tuple(
                        VesselState(
                            old.area + weight * (stage.area - old.area + dt * rate.area),
                            old.flow + weight * (stage.flow - old.flow + dt * rate.flow),
                        )
                        for old, stage, rate in zip(
                            before.states[name], current.states[name], rates, strict=True
                        )
                    )
                except ValueError as error:
                    msg = f'vessel {name!r} at t={current.time:g}: {error}'
                    raise ValueError(msg) from error
            pressures = {}
            for name, rate in boundaries.capacitor_pressure_rates.items():
                old = before.capacitor_pressures[name]
                pressure = old + weight * (current.capacitor_pressures[name] - old + dt * rate)
                try:
                    require_finite(capacitor_pressure=pressure)
                except ValueError as error:
                    msg = f'node {name!r} at t={time:g}: {error}'
                    raise ValueError(msg) from error
                pressures[name] = pressure
            current = NetworkSnapshot(time, states, pressures)
        limit = min(
            self._timestep_limit(current), self._explicit_timestep_limit(self._reconstruct(current))
        )
        return _ElasticTrial(
            current, limit, tuple(stage_fluxes), boundary_states, tuple(distal_flows)
        )

    def windkessel_state(
        self, name: str, reference_pressure: float, time: float
    ) -> tuple[WindkesselOutlet, float]:
        """Return the stage load and pressure at the conserved capacitor volume."""
        reference = self.nodes[name]
        if not isinstance(reference, WindkesselOutlet):
            msg = f'node {name!r} is not a Windkessel'
            raise TypeError(msg)
        modulation = self._coronary_loads.get(name)
        if modulation is None:
            return reference, reference_pressure
        load = modulation.load(reference, time)
        volume = reference.compliance * (reference_pressure - reference.distal_pressure)
        return load, load.distal_pressure + volume / load.compliance

    def _distal_flows(self, snapshot: NetworkSnapshot) -> dict[str, float]:
        return {
            name: load.distal_flow(pressure)
            for name, reference_pressure in snapshot.capacitor_pressures.items()
            for load, pressure in (self.windkessel_state(name, reference_pressure, snapshot.time),)
        }

    def _require_explicit_timestep(
        self, cells: Mapping[str, _VesselReconstruction], timestep: float
    ) -> None:
        limit = self._explicit_timestep_limit(cells)
        if timestep > limit:
            raise ExplicitStepLimitError(limit)

    def _explicit_timestep_limit(self, cells: Mapping[str, _VesselReconstruction]) -> float:
        return min(
            operator.explicit_timestep_limit(
                states, self._stage_friction(name, wall_force), cfl=self.cfl
            )
            for name, (operator, states, wall_force) in cells.items()
        )

    def _stage_friction(
        self, name: str, wall_force: tuple[float, ...] | None
    ) -> FluidFriction | None:
        vessel = self.vessels[name]
        forcing = vessel.pulsatile_forcing
        if wall_force is None or (forcing is not None and forcing.add_current_drag):
            return vessel.friction
        return None

    def _reconstruct(self, snapshot: NetworkSnapshot) -> dict[str, _VesselReconstruction]:
        reconstructed = {}
        for name, base_operator in self._quadratic.items():
            try:
                memory = self._memory.get(name)
                vessel = self.vessels[name]
                forcing = vessel.pulsatile_forcing
                correction, wall_force = forcing.at(snapshot.time) if forcing else (None, None)
                operator = base_operator
                if memory is not None:
                    factor = _distensibility_factor(vessel, snapshot.time)
                    operator = memory.reconstruction(
                        snapshot.wall_histories[name], correction, factor
                    )
                elif correction is not None:
                    operator = QuadraticFiniteVolume(vessel.operator, correction)
                reconstructed[name] = _VesselReconstruction(
                    operator, operator.reconstruct(snapshot.states[name]), wall_force
                )
            except ValueError as error:
                msg = f'vessel {name!r} at t={snapshot.time:g}: {error}'
                raise ValueError(msg) from error
        return reconstructed

    def _cardiac_stages(
        self,
        snapshot: NetworkSnapshot,
        reconstructed: Mapping[str, _VesselReconstruction],
        diagonal: float,
    ) -> dict[str, VentricularStage]:
        cardiac = {}
        for name, heart in self._hearts.items():
            ((vessel, end),) = self._connections[name]
            endpoint = JunctionEndpoint(end, *self._trace(vessel, end, snapshot, reconstructed))
            try:
                cardiac[name] = heart.stage(
                    endpoint, snapshot.ventricular_states[name], snapshot.time, diagonal
                )
            except ValueError as error:
                msg = f'ventricular inlet {name!r} at t={snapshot.time:g}: {error}'
                raise ValueError(msg) from error
        return cardiac

    def _coupled_rates(
        self, predictor: NetworkSnapshot, diagonal: float, timestep: float
    ) -> tuple[_NetworkRates, _NetworkRates, _StageBoundary]:
        states = dict(predictor.states)
        diffusion = {}
        for name, operator in self._diffusion.items():
            states[name], rates = operator.stage(states[name], diagonal)
            diffusion[name] = tuple(ConservedPair(0, rate) for rate in rates)
        histories, history_rates = {}, {}
        for name, operator in self._memory.items():
            histories[name], history_rates[name] = operator.stage(
                states[name], predictor.wall_histories[name], diagonal
            )
        stage = replace(predictor, states=states, wall_histories=histories)
        reconstruction = self._reconstruct(stage)
        self._require_explicit_timestep(reconstruction, timestep)
        cardiac = self._cardiac_stages(stage, reconstruction, diagonal)
        boundary: dict[_Connection, JunctionEndpoint] = {}
        boundaries = self._step_boundaries(stage, 0, boundary, reconstruction, cardiac)
        fluxes = boundaries.fluxes
        transport = {
            name: operator.residual(
                cells, fluxes[name], self._stage_friction(name, wall_force), wall_force
            )
            for name, (operator, cells, wall_force) in reconstruction.items()
        }
        hearts = {
            name: _HeartRates(
                valve.mitral.state.flow - valve.aortic.state.flow,
                ValveRates(opening=valve.mitral.rates.opening),
                ValveRates(opening=valve.aortic.rates.opening),
            )
            for name, valve in cardiac.items()
        }
        inertance = {
            name: _HeartRates(
                mitral=ValveRates(flow=valve.mitral.rates.flow),
                aortic=ValveRates(flow=valve.aortic.rates.flow),
            )
            for name, valve in cardiac.items()
        }
        return (
            _NetworkRates(transport, boundaries.capacitor_pressure_rates, hearts),
            _NetworkRates(diffusion, {}, inertance, history_rates),
            _StageBoundary(fluxes, boundary, cardiac, self._distal_flows(stage)),
        )

    def _predict(
        self, base: NetworkSnapshot, time: float, terms: Sequence[tuple[float, _NetworkRates]]
    ) -> NetworkSnapshot:
        cells = {}
        for name, states in base.states.items():
            rates = [(scale, step.cells[name]) for scale, step in terms if name in step.cells]
            cells[name] = predict_cells(states, rates)
        pressures = {
            name: pressure + fsum(scale * rate.pressures.get(name, 0.0) for scale, rate in terms)
            for name, pressure in base.capacitor_pressures.items()
        }
        hearts = {}
        for name, heart in self._hearts.items():
            state = base.ventricular_states[name]
            rates = [(scale, step.hearts[name]) for scale, step in terms]
            hearts[name] = VentricularInletState(
                state.volume + fsum(scale * rate.volume for scale, rate in rates),
                predict_valve(
                    heart.mitral_valve,
                    state.mitral,
                    ((scale, rate.mitral) for scale, rate in rates),
                ),
                predict_valve(
                    heart.aortic_valve,
                    state.aortic,
                    ((scale, rate.aortic) for scale, rate in rates),
                ),
            )
        histories = {
            name: _predict_histories(
                history,
                [(scale, rate.histories[name]) for scale, rate in terms if name in rate.histories],
            )
            for name, history in base.wall_histories.items()
        }
        return NetworkSnapshot(time, cells, pressures, hearts, histories)

    def _valve_surfaces(self, resolved: Mapping[str, VentricularStage]) -> tuple[float, ...]:
        return tuple(
            value
            for name, heart in self._hearts.items()
            for valve, stage in (
                (heart.mitral_valve, resolved[name].mitral),
                (heart.aortic_valve, resolved[name].aortic),
            )
            for value in (
                (stage.pressure_drop, stage.state.opening - VALVE_EVENT_OPENING_FRACTION)
                if isinstance(valve, MynardValve)
                else (stage.pressure_drop,)
            )
        )

    def _trial_coupled(self, before: NetworkSnapshot, end: float) -> _CoupledTrial:
        stiff = (
            self._memory
            or self._diffusion
            or any(
                isinstance(valve, MynardValve)
                for heart in self._hearts.values()
                for valve in (heart.mitral_valve, heart.aortic_valve)
            )
        )
        after, stages = runge_kutta_step(
            ARK3 if stiff else SSPRK3,
            (before.time, end),
            lambda time, terms: self._predict(before, time, terms),
            lambda stage, diagonal: self._coupled_rates(stage, diagonal, end - before.time),
        )
        reconstructed = self._reconstruct(after)
        limit = min(self._timestep_limit(after), self._explicit_timestep_limit(reconstructed))
        resolved = {}
        if self._hearts:
            # The implicit tableau is stiffly accurate. Carry its last valve
            # flows directly to avoid cancelling large terms near closure.
            hearts = {
                name: VentricularInletState(
                    state.volume,
                    stiff_valve_state(
                        self._hearts[name].mitral_valve,
                        state.mitral,
                        stages[-1][1].hearts[name].mitral.state,
                    ),
                    stiff_valve_state(
                        self._hearts[name].aortic_valve,
                        state.aortic,
                        stages[-1][1].hearts[name].aortic.state,
                    ),
                )
                for name, state in after.ventricular_states.items()
            }
            after = replace(after, ventricular_states=hearts)
            resolved = self._cardiac_stages(after, reconstructed, 0)
            after = replace(
                after,
                ventricular_states={
                    name: VentricularInletState(
                        state.volume, resolved[name].mitral.state, resolved[name].aortic.state
                    )
                    for name, state in after.ventricular_states.items()
                },
            )
        return _CoupledTrial(after, limit, stages, resolved)

    def _coupled_step(
        self, before: NetworkSnapshot, end: float, on_step: Callable[[NetworkStep], None] | None
    ) -> tuple[NetworkSnapshot, float]:
        initial = self._cardiac_stages(before, self._reconstruct(before), 0) if self._hearts else {}
        trial = accept_step(
            before.time,
            end,
            lambda time: self._trial_coupled(before, time),
            lambda result: self._valve_surfaces(result.valves),
            self._valve_surfaces(initial),
        )
        if on_step is not None:
            on_step(self._coupled_observation(before, trial, initial))
        return trial.state, trial.timestep_limit

    def _coupled_observation(
        self,
        before: NetworkSnapshot,
        trial: _CoupledTrial,
        initial: Mapping[str, VentricularStage],
    ) -> NetworkStep:
        after, _, stages, resolved = trial
        fluxes = {
            name: _weighted_fluxes(tuple((weight, data.fluxes[name]) for weight, data in stages))
            for name in self.vessels
        }
        ventricular_fluxes = {
            name: (
                fsum(weight * data.hearts[name].mitral.state.flow for weight, data in stages),
                fluxes[self._connections[name][0][0]].inlet.area,
            )
            for name in self._hearts
        }
        interval = before.time, after.time
        valve_events = {
            name: VentricularValveEvents(
                _valve_transition(heart.mitral_valve, old.mitral, new.mitral, interval),
                _valve_transition(heart.aortic_valve, old.aortic, new.aortic, interval),
            )
            for name, heart in self._hearts.items()
            for old, new in ((initial[name], resolved[name]),)
        }
        return NetworkStep(
            before,
            after,
            MappingProxyType(fluxes),
            MappingProxyType(stages[0][1].states),
            MappingProxyType(ventricular_fluxes),
            MappingProxyType(valve_events),
            _weighted_distal_flows(
                (weight, stage.windkessel_distal_flows) for weight, stage in stages
            ),
        )

    def instantaneous_boundary_states(
        self, snapshot: NetworkSnapshot
    ) -> dict[_Connection, JunctionEndpoint]:
        """Resolve boundary states at a third-order snapshot for point sampling."""
        if not self._quadratic:
            msg = 'instantaneous boundary states require third-order integration'
            raise ValueError(msg)
        return self._instantaneous_boundaries(snapshot, self._reconstruct(snapshot))

    def _instantaneous_boundaries(
        self, snapshot: NetworkSnapshot, reconstructed: Mapping[str, _VesselReconstruction]
    ) -> dict[_Connection, JunctionEndpoint]:
        states: dict[_Connection, JunctionEndpoint] = {}
        cardiac = self._cardiac_stages(snapshot, reconstructed, 0)
        self._step_boundaries(snapshot, 0, states, reconstructed, cardiac)
        return states

    def phase_profile(self, snapshot: NetworkSnapshot) -> dict[str, VesselPhaseProfile]:
        """Sample the full network at one accepted phase for a subsequent beat."""
        if not self._quadratic:
            msg = 'pulsatile phase sampling requires third-order integration'
            raise ValueError(msg)
        reconstructed = self._reconstruct(snapshot)
        endpoints = self._instantaneous_boundaries(snapshot, reconstructed)
        profiles = {}
        for name, (operator, cells, _) in reconstructed.items():
            inlet = endpoints.get((name, VesselEnd.INLET))
            outlet = endpoints.get((name, VesselEnd.OUTLET))
            faces = (
                inlet.state if inlet is not None else cells[0].left,
                *(
                    VesselState(
                        (left.right.area + right.left.area) / 2,
                        (left.right.flow + right.left.flow) / 2,
                    )
                    for left, right in pairwise(cells)
                ),
                outlet.state if outlet is not None else cells[-1].right,
            )
            pressures = [
                face.wall.pressure(state.area)
                for face, state in zip(operator.faces, faces, strict=True)
            ]
            for index, cell in enumerate(cells):
                walls = (
                    operator.taper[index].gauss
                    if operator.taper
                    else (operator.faces[index].wall,) * 2
                )
                pressures.extend(
                    wall.pressure(state.area) for wall, state in zip(walls, cell.gauss, strict=True)
                )
            profiles[name] = VesselPhaseProfile(
                faces, tuple(cell.gauss for cell in cells), tuple(pressures)
            )
        return profiles

    def viscous_pressure(
        self, vessel: str, states: tuple[VesselState, ...], position: float
    ) -> float:
        """Return the high-order viscous pressure contribution at a probe."""
        operator = self._diffusion.get(vessel)
        return operator.pressure(states, position) if operator is not None else 0.0

    def reconstructed_probe_state(
        self,
        vessel: str,
        snapshot: NetworkSnapshot,
        position: tuple[int, float],
        wall: WallLaw,
    ) -> tuple[VesselState, WallLaw]:
        """Evaluate a third-order probe using the solver's local reconstruction."""
        index, offset = position
        operator = self._quadratic[vessel]
        if memory := self._memory.get(vessel):
            history = snapshot.wall_histories[vessel]
            factor = _distensibility_factor(self.vessels[vessel], snapshot.time)
            wall = memory.walls(history, factor)((index + 0.5 + offset) * operator.width)
            operator = memory.reconstruction(history, distensibility_factor=factor)
        return operator.sample(snapshot.states[vessel], index, offset, wall), wall


def _coronary_loads(
    vessels: Mapping[str, NetworkVessel],
    nodes: Mapping[str, NetworkNode],
    memories: Mapping[str, ReymondMemory],
) -> Mapping[str, CoronaryDrive]:
    loads = {}
    for name, vessel in vessels.items():
        if (drive := vessel.coronary_drive) is not None:
            if name not in memories:
                msg = f'coronary vessel {name!r} requires a viscoelastic Reymond wall'
                raise ValueError(msg)
            if isinstance(nodes[vessel.outlet], WindkesselOutlet):
                loads[vessel.outlet] = drive
    return MappingProxyType(loads)


def _distensibility_factor(vessel: NetworkVessel, time: float) -> float:
    drive = vessel.coronary_drive
    return drive.distensibility(1.0, time) if drive is not None else 1.0


def _predict_histories(history: History, terms: Sequence[tuple[float, HistoryRates]]) -> History:
    return tuple(
        HolensteinHistory(
            tuple(
                value + fsum(scale * rates[cell][mode] for scale, rates in terms)
                for mode, value in enumerate(state.areas)
            )
        )
        for cell, state in enumerate(history)
    )


def _valve_transition(
    valve: CardiacValve | None, old: ValveStage, new: ValveStage, interval: tuple[float, float]
) -> ValveTransition | None:
    if isinstance(valve, MynardValve):
        previous = old.state.opening - VALVE_EVENT_OPENING_FRACTION
        current = new.state.opening - VALVE_EVENT_OPENING_FRACTION
    else:
        previous, current = old.pressure_drop, new.pressure_drop
    opens = current > 0
    if (previous > 0) == opens:
        return None
    start, end = interval
    # Time the opening at the start when the valve departs from a
    # root that is already on the time grid.
    time = start if opens and previous == 0 else end
    return ValveTransition(time, opens)


def _weighted_fluxes(stages: tuple[tuple[float, BoundaryFluxes], ...]) -> BoundaryFluxes:
    return BoundaryFluxes(
        ConservedPair(
            fsum(weight * flux.inlet.area for weight, flux in stages),
            fsum(weight * flux.inlet.flow for weight, flux in stages),
        ),
        ConservedPair(
            fsum(weight * flux.outlet.area for weight, flux in stages),
            fsum(weight * flux.outlet.flow for weight, flux in stages),
        ),
    )


def _weighted_distal_flows(
    stages: Iterable[tuple[float, Mapping[str, float]]],
) -> Mapping[str, float]:
    rows = tuple(stages)
    return MappingProxyType(
        {name: fsum(weight * flows[name] for weight, flows in rows) for name in rows[0][1]}
    )


def _known_breakpoints(nodes: Iterable[NetworkNode]) -> tuple[TimeKnots, ...]:
    knots = []
    for node in nodes:
        if isinstance(node, NetworkInlet) and node.knots is not None:
            knots.append(node.knots)
        if isinstance(node, VentricularInlet):
            if node.activation_knots is not None:
                knots.append(node.activation_knots)
            if node.atrial_knots is not None:
                knots.append(node.atrial_knots)
    return tuple(knots)


def _average_fluxes(stages: tuple[BoundaryFluxes, ...]) -> BoundaryFluxes:
    """Return the effective SSPRK3 flux for the accepted step's volume budget."""
    first, second, third = stages
    return BoundaryFluxes(
        ConservedPair(
            (first.inlet.area + second.inlet.area + 4 * third.inlet.area) / 6,
            (first.inlet.flow + second.inlet.flow + 4 * third.inlet.flow) / 6,
        ),
        ConservedPair(
            (first.outlet.area + second.outlet.area + 4 * third.outlet.area) / 6,
            (first.outlet.flow + second.outlet.flow + 4 * third.outlet.flow) / 6,
        ),
    )

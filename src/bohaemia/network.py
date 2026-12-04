"""Oriented elastic vessels advanced on a common time grid."""

from dataclasses import dataclass, field
from math import inf
from types import MappingProxyType
from typing import TYPE_CHECKING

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
from bohaemia.discretisation._stepping import (
    advance_cells,
    maximum_signal_speed,
    next_time,
    require_cfl,
    require_time_interval,
)
from bohaemia.vessel import VesselEnd

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Mapping, Sequence

    from bohaemia.discretisation.finite_volume import ConservedPair, ElasticOperator
    from bohaemia.vessel import FluidFriction, VesselState


@dataclass(frozen=True, slots=True)
class NetworkVessel:
    """Discretised vessel oriented from inlet to outlet, with optional distributed friction."""

    operator: ElasticOperator
    inlet: str
    outlet: str
    friction: FluidFriction | None = None


type NetworkNode = (
    NetworkInlet | VentricularInlet | TerminalImpedance | WindkesselOutlet | NetworkJunction
)
type _Connection = tuple[str, VesselEnd]
_MIN_JUNCTION_ENDPOINTS = 2


@dataclass(frozen=True, slots=True)
class NetworkSnapshot:
    """Vessel, Windkessel and ventricular states at the same time in seconds."""

    time: float
    states: Mapping[str, tuple[VesselState, ...]]
    capacitor_pressures: Mapping[str, float] = field(default_factory=dict)
    ventricular_states: Mapping[str, VentricularInletState] = field(default_factory=dict)

    def __post_init__(self) -> None:
        """Store the state mappings as read-only."""
        object.__setattr__(self, 'states', MappingProxyType(dict(self.states)))
        object.__setattr__(
            self, 'capacitor_pressures', MappingProxyType(dict(self.capacitor_pressures))
        )
        object.__setattr__(
            self, 'ventricular_states', MappingProxyType(dict(self.ventricular_states))
        )


@dataclass(frozen=True, slots=True)
class NetworkStep:
    """Accepted step and the boundary data used over its interval."""

    before: NetworkSnapshot
    after: NetworkSnapshot
    boundary_fluxes: Mapping[str, BoundaryFluxes]
    boundary_states: Mapping[_Connection, JunctionEndpoint]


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
    _connections: Mapping[str, tuple[_Connection, ...]] = field(
        init=False, repr=False, compare=False
    )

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

        object.__setattr__(self, 'vessels', MappingProxyType(vessels))
        object.__setattr__(self, 'nodes', MappingProxyType(nodes))
        object.__setattr__(
            self,
            '_connections',
            MappingProxyType({name: tuple(ends) for name, ends in connections.items()}),
        )

    def solve(  # noqa: PLR0913 - the step observer preserves the existing solver interface.
        self,
        initial_states: Mapping[str, Sequence[VesselState]],
        *,
        end_time: float,
        start_time: float = 0.0,
        initial_capacitor_pressures: Mapping[str, float] | None = None,
        initial_ventricular_states: Mapping[str, VentricularInletState] | None = None,
        on_step: Callable[[NetworkStep], None] | None = None,
    ) -> Iterator[NetworkSnapshot]:
        """Yield the initial network and each accepted step through the end time.

        Capacitor pressures in Pa default to the corresponding distal pressures. A supplied
        mapping must contain one value for each Windkessel node, keyed by node name.
        Initialise each ventricular inlet by node name with its volume and valve states.
        When supplied, call on_step with the accepted fluxes before yielding the new snapshot.
        """
        require_time_interval(start_time, end_time)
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
        snapshot = NetworkSnapshot(start_time, states, pressures, ventricles)
        timestep_limit = self._timestep_limit(snapshot)
        yield snapshot

        while snapshot.time < end_time:
            step_time = next_time(snapshot.time, end_time, timestep_limit)
            snapshot = self._step(snapshot, step_time, on_step)
            timestep_limit = self._timestep_limit(snapshot)
            yield snapshot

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
        limit = inf
        for name, vessel in self.vessels.items():
            operator = vessel.operator
            try:
                speed = maximum_signal_speed(operator, snapshot.states[name], snapshot.time)
            except ValueError as error:
                msg = f'vessel {name!r}: {error}'
                raise ValueError(msg) from error
            limit = min(limit, self.cfl * operator.grid.cell_width / speed)
        return limit

    def _step_boundaries(
        self,
        snapshot: NetworkSnapshot,
        timestep: float,
        boundary_states: dict[_Connection, JunctionEndpoint] | None,
    ) -> tuple[dict[str, BoundaryFluxes], dict[str, float], dict[str, VentricularInletState]]:
        fluxes: dict[_Connection, ConservedPair] = {}
        capacitor_pressures = {}
        ventricular_states = {}
        for name, node in self.nodes.items():
            connections = self._connections[name]
            try:
                endpoints = MappingProxyType(
                    {
                        vessel: JunctionEndpoint(
                            end,
                            *self.vessels[vessel].operator.endpoint(
                                end, snapshot.states[vessel][0 if end is VesselEnd.INLET else -1]
                            ),
                        )
                        for vessel, end in connections
                    }
                )
                if isinstance(node, WindkesselOutlet):
                    ((vessel, endpoint),) = endpoints.items()
                    state, capacitor_pressures[name] = node.step(
                        endpoint.operator.wall,
                        endpoint.state,
                        capacitor_pressure=snapshot.capacitor_pressures[name],
                        timestep=timestep,
                    )
                    resolved = {vessel: endpoint.operator.physical_flux(state)}
                    if boundary_states is not None:
                        boundary_states[vessel, endpoint.end] = JunctionEndpoint(
                            endpoint.end,
                            endpoint.operator,
                            state,
                        )
                elif isinstance(node, VentricularInlet):
                    ((vessel, endpoint),) = endpoints.items()
                    state, ventricular_states[name] = node.step(
                        endpoint,
                        snapshot.ventricular_states[name],
                        time=snapshot.time,
                        timestep=timestep,
                    )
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
        return boundary_fluxes, capacitor_pressures, ventricular_states

    def _step(
        self,
        snapshot: NetworkSnapshot,
        next_time: float,
        on_step: Callable[[NetworkStep], None] | None,
    ) -> NetworkSnapshot:
        boundary_states: dict[_Connection, JunctionEndpoint] = {}
        fluxes, capacitor_pressures, ventricular_states = self._step_boundaries(
            snapshot,
            next_time - snapshot.time,
            boundary_states if on_step is not None else None,
        )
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
        after = NetworkSnapshot(next_time, updated, capacitor_pressures, ventricular_states)
        if on_step is not None:
            on_step(
                NetworkStep(
                    snapshot,
                    after,
                    MappingProxyType(fluxes),
                    MappingProxyType(boundary_states),
                )
            )
        return after

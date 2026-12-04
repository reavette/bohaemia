"""CFL-controlled integration of an elastic vessel with optional fluid friction."""

from dataclasses import dataclass
from math import nextafter
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.state import VesselState

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Sequence

    from bohaemia.finite_volume import ConservedPair, ElasticOperator
    from bohaemia.friction import FluidFriction


@dataclass(frozen=True, slots=True)
class BoundaryFluxes:
    """Inlet and outlet fluxes, both oriented downstream."""

    inlet: ConservedPair
    outlet: ConservedPair


@dataclass(frozen=True, slots=True)
class VesselSnapshot:
    """Cell states at a time in seconds, ordered from inlet to outlet."""

    time: float
    states: tuple[VesselState, ...]


def _require_cfl(cfl: float) -> None:
    require_finite(cfl=cfl, positive=True)
    if cfl > 1:
        msg = 'cfl must be at most 1'
        raise ValueError(msg)


def _require_time_interval(start_time: float, end_time: float) -> None:
    require_finite(start_time=start_time, end_time=end_time)
    if end_time < start_time:
        msg = 'end_time must be at or after start_time'
        raise ValueError(msg)


def _next_time(time: float, end_time: float, timestep_limit: float) -> float:
    next_time = min(end_time, time + timestep_limit)
    # Round down if adding the timestep rounded the interval above its limit.
    if next_time - time > timestep_limit:
        next_time = nextafter(next_time, time)
    timestep = next_time - time
    if timestep <= 0:
        msg = f'CFL timestep cannot advance time at t={time:g}'
        raise ValueError(msg)
    require_finite(timestep=timestep)
    return next_time


def _maximum_signal_speed(operator: ElasticOperator, snapshot: VesselSnapshot) -> float:
    max_speed = 0.0
    for index, state in enumerate(snapshot.states):
        try:
            signal_speed = operator.cell_signal_speed(index, state)
            require_finite(signal_speed=signal_speed, positive=True)
        except ValueError as error:
            msg = f'cell {index} at t={snapshot.time:g}: {error}'
            raise ValueError(msg) from error
        max_speed = max(max_speed, signal_speed)
    return max_speed


def _advance_vessel(
    operator: ElasticOperator,
    snapshot: VesselSnapshot,
    next_time: float,
    fluxes: BoundaryFluxes,
    *,
    friction: FluidFriction | None = None,
) -> VesselSnapshot:
    timestep = next_time - snapshot.time
    residuals = operator.residual(
        snapshot.states, inlet_flux=fluxes.inlet, outlet_flux=fluxes.outlet
    )
    updated = []
    for index, (state, rate) in enumerate(zip(snapshot.states, residuals, strict=True)):
        try:
            transported = VesselState(
                area=state.area + timestep * rate.area,
                flow=state.flow + timestep * rate.flow,
            )
            if friction is not None:
                transported = friction.advance(
                    transported, density=operator.density, timestep=timestep
                )
            updated.append(transported)
        except ValueError as error:
            msg = f'cell {index} at t={next_time:g}: {error}'
            raise ValueError(msg) from error
    return VesselSnapshot(next_time, tuple(updated))


@dataclass(frozen=True, slots=True)
class ElasticVesselSolver:
    """Advance an elastic finite-volume operator with an explicit CFL limit."""

    operator: ElasticOperator
    cfl: float = 0.5
    friction: FluidFriction | None = None

    def __post_init__(self) -> None:
        """Require a CFL number in the interval (0, 1]."""
        _require_cfl(self.cfl)

    def solve(
        self,
        initial_states: Sequence[VesselState],
        *,
        end_time: float,
        boundary_fluxes: Callable[[VesselSnapshot], BoundaryFluxes],
        start_time: float = 0.0,
    ) -> Iterator[VesselSnapshot]:
        """Yield the initial state and each accepted step through the requested end time.

        The boundary callback returns fluxes for the snapshot at the start of each step.
        When enabled, friction damps the flow after the flux update, at the updated area.
        """
        _require_time_interval(start_time, end_time)

        states = tuple(initial_states)
        if len(states) != self.operator.grid.cell_count:
            msg = 'initial_states must contain one entry per grid cell'
            raise ValueError(msg)

        snapshot = VesselSnapshot(start_time, states)
        max_speed = _maximum_signal_speed(self.operator, snapshot)
        yield snapshot

        courant_length = self.cfl * self.operator.grid.cell_width
        while snapshot.time < end_time:
            next_time = _next_time(snapshot.time, end_time, courant_length / max_speed)
            fluxes = boundary_fluxes(snapshot)
            snapshot = _advance_vessel(
                self.operator, snapshot, next_time, fluxes, friction=self.friction
            )
            max_speed = _maximum_signal_speed(self.operator, snapshot)
            yield snapshot

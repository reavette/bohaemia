"""CFL-controlled integration of an elastic vessel with optional fluid friction."""

from dataclasses import dataclass
from typing import TYPE_CHECKING

from bohaemia.discretisation._stepping import (
    advance_cells,
    maximum_signal_speed,
    next_time,
    require_cfl,
    require_time_interval,
)

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Sequence

    from bohaemia.discretisation.finite_volume import BoundaryFluxes, ElasticOperator
    from bohaemia.vessel import FluidFriction, VesselState


@dataclass(frozen=True, slots=True)
class VesselSnapshot:
    """Cell states at a time in seconds, ordered from inlet to outlet."""

    time: float
    states: tuple[VesselState, ...]


@dataclass(frozen=True, slots=True)
class ElasticVesselSolver:
    """Advance an elastic finite-volume operator with an explicit CFL limit."""

    operator: ElasticOperator
    cfl: float = 0.5
    friction: FluidFriction | None = None

    def __post_init__(self) -> None:
        """Require a CFL number in the interval (0, 1]."""
        require_cfl(self.cfl)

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
        require_time_interval(start_time, end_time)

        states = tuple(initial_states)
        if len(states) != self.operator.grid.cell_count:
            msg = 'initial_states must contain one entry per grid cell'
            raise ValueError(msg)

        snapshot = VesselSnapshot(start_time, states)
        max_speed = maximum_signal_speed(self.operator, snapshot.states, snapshot.time)
        yield snapshot

        courant_length = self.cfl * self.operator.grid.cell_width
        while snapshot.time < end_time:
            step_time = next_time(snapshot.time, end_time, courant_length / max_speed)
            fluxes = boundary_fluxes(snapshot)
            states = advance_cells(
                self.operator,
                snapshot.states,
                fluxes,
                time_interval=(snapshot.time, step_time),
                friction=self.friction,
            )
            snapshot = VesselSnapshot(step_time, states)
            max_speed = maximum_signal_speed(self.operator, snapshot.states, snapshot.time)
            yield snapshot

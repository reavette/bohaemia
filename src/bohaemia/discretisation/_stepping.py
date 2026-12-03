"""Time-step operations shared by the single-vessel and network solvers."""

from math import fsum, nextafter
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.discretisation._wall_viscosity import advance_wall_viscosity
from bohaemia.vessel import VesselState

if TYPE_CHECKING:
    from collections.abc import Sequence

    from bohaemia.discretisation.finite_volume import BoundaryFluxes, ConservedPair, ElasticOperator
    from bohaemia.vessel import FluidFriction


def require_cfl(cfl: float) -> None:
    """Validate the Courant number."""
    require_finite(cfl=cfl, positive=True)
    if cfl > 1:
        msg = 'cfl must be at most 1'
        raise ValueError(msg)


def require_time_interval(start_time: float, end_time: float) -> None:
    """Validate the simulation time interval."""
    require_finite(start_time=start_time, end_time=end_time)
    if end_time < start_time:
        msg = 'end_time must be at or after start_time'
        raise ValueError(msg)


def next_time(time: float, end_time: float, timestep_limit: float) -> float:
    """Return the next representable time within the timestep limit."""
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


def maximum_signal_speed(
    operator: ElasticOperator, states: tuple[VesselState, ...], time: float
) -> float:
    """Return the fastest characteristic speed across the vessel cells."""
    max_speed = 0.0
    for index, state in enumerate(states):
        try:
            signal_speed = operator.cell_signal_speed(index, state)
            require_finite(signal_speed=signal_speed, positive=True)
        except ValueError as error:
            msg = f'cell {index} at t={time:g}: {error}'
            raise ValueError(msg) from error
        max_speed = max(max_speed, signal_speed)
    return max_speed


def advance_cells(
    operator: ElasticOperator,
    states: tuple[VesselState, ...],
    fluxes: BoundaryFluxes,
    *,
    time_interval: tuple[float, float],
    friction: FluidFriction | None = None,
) -> tuple[VesselState, ...]:
    """Apply transport, fluid friction and Kelvin-Voigt wall diffusion in sequence."""
    time, end_time = time_interval
    timestep = end_time - time
    residuals = operator.residual(states, inlet_flux=fluxes.inlet, outlet_flux=fluxes.outlet)
    updated = []
    for index, (state, rate) in enumerate(zip(states, residuals, strict=True)):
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
            msg = f'cell {index} at t={end_time:g}: {error}'
            raise ValueError(msg) from error
    return advance_wall_viscosity(operator, tuple(updated), timestep)


def predict_cells(
    states: tuple[VesselState, ...], rates: Sequence[tuple[float, tuple[ConservedPair, ...]]]
) -> tuple[VesselState, ...]:
    """Apply a weighted sum of stage derivatives to the original cell averages."""
    return tuple(
        VesselState(
            state.area + fsum(scale * values[i].area for scale, values in rates),
            state.flow + fsum(scale * values[i].flow for scale, values in rates),
        )
        for i, state in enumerate(states)
    )

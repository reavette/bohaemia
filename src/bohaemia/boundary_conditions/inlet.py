"""Vessel inlet with prescribed volumetric flow."""

from dataclasses import dataclass
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.boundary_conditions._subcritical import solve_boundary_state
from bohaemia.vessel import VesselEnd

if TYPE_CHECKING:
    from collections.abc import Callable

    from bohaemia.discretisation._runge_kutta import TimeKnots
    from bohaemia.vessel import VesselState, WallLaw


@dataclass(frozen=True, slots=True)
class NetworkInlet:
    """Prescribed volumetric inflow in m³/s as a function of time in seconds."""

    flow: Callable[[float], float]
    knots: TimeKnots | None = None


def prescribed_inlet_state(wall: WallLaw, interior: VesselState, *, flow: float) -> VesselState:
    """Solve the inlet state at the prescribed downstream flow in m³/s and fixed W-."""
    require_finite(inlet_flow=flow)
    return solve_boundary_state(wall, interior, VesselEnd.INLET, lambda state: state.flow - flow)

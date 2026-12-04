"""Vessel outlet with a linear pressure-flow relation."""

from dataclasses import dataclass
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.boundary_conditions._subcritical import pressure_flow_state, solve_boundary_state
from bohaemia.vessel import VesselEnd
from bohaemia.vessel.wall import ReymondElasticWallLaw

if TYPE_CHECKING:
    from bohaemia.vessel import VesselState, WallLaw


@dataclass(frozen=True, slots=True)
class TerminalImpedance:
    """Outlet law P - reference_pressure = impedance * (Q - reference_flow).

    Use Pa, m³/s and Pa·s/m³. A resistance to a fixed distal pressure uses reference_flow=0.
    """

    impedance: float
    reference_pressure: float
    reference_flow: float = 0.0

    def __post_init__(self) -> None:
        """Validate the reference and require non-negative impedance."""
        require_finite(
            impedance=self.impedance,
            reference_pressure=self.reference_pressure,
            reference_flow=self.reference_flow,
        )
        if self.impedance < 0:
            msg = 'impedance must be non-negative'
            raise ValueError(msg)

    @classmethod
    def matched(cls, wall: WallLaw) -> TerminalImpedance:
        """Match the linear forward-wave impedance at the wall reference state at rest."""
        impedance = wall.density * wall.reference_wave_speed / wall.reference_area
        return cls(impedance, wall.reference_pressure)

    def state(self, wall: WallLaw, interior: VesselState) -> VesselState:
        """Solve the outlet state at the specified impedance and fixed W+."""
        if isinstance(wall, ReymondElasticWallLaw):
            return pressure_flow_state(
                wall,
                interior,
                VesselEnd.OUTLET,
                self.reference_pressure - self.impedance * self.reference_flow,
                self.impedance,
            )

        def residual(state: VesselState) -> float:
            pressure_change = wall.pressure(state.area) - self.reference_pressure
            return pressure_change - self.impedance * (state.flow - self.reference_flow)

        return solve_boundary_state(wall, interior, VesselEnd.OUTLET, residual)

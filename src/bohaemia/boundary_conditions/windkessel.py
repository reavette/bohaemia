"""Three-element Windkessel outlet for an elastic vessel."""

from dataclasses import dataclass
from math import exp, expm1
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.boundary_conditions.impedance import TerminalImpedance

if TYPE_CHECKING:
    from bohaemia.vessel.state import VesselState
    from bohaemia.vessel.wall import WallLaw


@dataclass(frozen=True, slots=True)
class WindkesselOutlet:
    """An RCR load with fixed distal pressure and independent capacitor pressure state.

    Resistances use Pa·s/m³, compliance uses m³/Pa and pressures use Pa.
    Distal and capacitor pressures share the vessel wall law's pressure datum.
    """

    proximal_resistance: float
    distal_resistance: float
    compliance: float
    distal_pressure: float

    def __post_init__(self) -> None:
        """Require finite parameters and strictly positive resistance and compliance."""
        require_finite(
            proximal_resistance=self.proximal_resistance,
            distal_resistance=self.distal_resistance,
            compliance=self.compliance,
            positive=True,
        )
        require_finite(distal_pressure=self.distal_pressure)
        require_finite(time_constant=self.time_constant, positive=True)

    @property
    def time_constant(self) -> float:
        """Return the decay time R₂C in seconds."""
        return self.distal_resistance * self.compliance

    def pressure_coefficients(
        self, capacitor_pressure: float, *, timestep: float
    ) -> tuple[float, float]:
        """Return the pressure offset and flow coefficient for the updated capacitor."""
        require_finite(capacitor_pressure=capacitor_pressure)
        require_finite(timestep=timestep, positive=True)
        decay_exponent = -timestep / self.time_constant
        weight = -expm1(decay_exponent)
        pressure_offset = capacitor_pressure
        if capacitor_pressure != self.distal_pressure:
            pressure_offset = (
                exp(decay_exponent) * capacitor_pressure + weight * self.distal_pressure
            )
        return pressure_offset, weight * self.distal_resistance

    def advance_pressure(self, *, capacitor_pressure: float, flow: float, timestep: float) -> float:
        """Advance capacitor pressure exactly for constant inflow in m³/s over the step."""
        require_finite(outlet_flow=flow)
        offset, resistance = self.pressure_coefficients(capacitor_pressure, timestep=timestep)
        pressure = offset + resistance * flow
        require_finite(capacitor_pressure=pressure)
        return pressure

    def instantaneous_state(
        self, wall: WallLaw, interior: VesselState, *, capacitor_pressure: float
    ) -> VesselState:
        """Resolve the outlet against the capacitor pressure at the current stage."""
        return TerminalImpedance(self.proximal_resistance, capacitor_pressure).state(wall, interior)

    def pressure_rate(self, capacitor_pressure: float, flow: float) -> float:
        """Return the capacitor pressure derivative in Pa/s."""
        return (flow - self.distal_flow(capacitor_pressure)) / self.compliance

    def distal_flow(self, capacitor_pressure: float) -> float:
        """Return the instantaneous flow through the distal resistance."""
        return (capacitor_pressure - self.distal_pressure) / self.distal_resistance

    def mean_distal_flow(self, capacitor_pressure: float, inflow: float, timestep: float) -> float:
        """Average the distal flow under constant inflow over an exact pressure step."""
        require_finite(timestep=timestep, positive=True)
        scaled_time = timestep / self.time_constant
        weight = -expm1(-scaled_time) / scaled_time if scaled_time else 1.0
        return weight * self.distal_flow(capacitor_pressure) + (1 - weight) * inflow

    def step(
        self,
        wall: WallLaw,
        interior: VesselState,
        *,
        capacitor_pressure: float,
        timestep: float,
    ) -> tuple[VesselState, float]:
        """Return the outlet state and capacitor pressure at the end of the step.

        Hold the outgoing characteristic and the solved outlet flow constant over the
        step. Evaluate the proximal pressure drop against the updated capacitor pressure.
        """
        offset, resistance = self.pressure_coefficients(capacitor_pressure, timestep=timestep)
        impedance = TerminalImpedance(self.proximal_resistance + resistance, offset)
        state = impedance.state(wall, interior)
        pressure = offset + resistance * state.flow
        require_finite(capacitor_pressure=pressure)
        return state, pressure

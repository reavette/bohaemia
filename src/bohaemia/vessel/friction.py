"""Cross-section-averaged fluid friction for a circular vessel."""

from dataclasses import dataclass
from math import exp, pi

from bohaemia._validation import require_finite
from bohaemia.vessel.state import VesselState


@dataclass(frozen=True, slots=True)
class FluidFriction:
    """Newtonian dynamic viscosity in Pa·s and a dimensionless radial profile exponent.

    An exponent of 2 gives a parabolic profile. The default exponent of 9 gives a flatter core.
    """

    dynamic_viscosity: float
    profile_exponent: float = 9.0

    def __post_init__(self) -> None:
        """Require non-negative viscosity and a positive profile exponent."""
        require_finite(dynamic_viscosity=self.dynamic_viscosity)
        require_finite(profile_exponent=self.profile_exponent, positive=True)
        if self.dynamic_viscosity < 0:
            msg = 'dynamic_viscosity must be non-negative'
            raise ValueError(msg)

    def decay_rate(self, state: VesselState, density: float) -> float:
        """Return the local decay rate in inverse seconds."""
        require_finite(density=density, positive=True)
        return (
            (self.dynamic_viscosity / density) * (self.profile_exponent + 2) * (2 * pi) / state.area
        )

    def momentum_source(self, state: VesselState, *, density: float) -> float:
        """Return the signed source for volumetric flow in m³/s², with density in kg/m³."""
        rate = self.decay_rate(state, density)
        source = -state.flow * rate if state.flow else 0.0
        require_finite(momentum_source=source)
        return source

    def advance(self, state: VesselState, *, density: float, timestep: float) -> VesselState:
        """Integrate the friction source exactly at fixed area over a step in seconds."""
        require_finite(timestep=timestep, positive=True)
        attenuation = exp(-timestep * self.decay_rate(state, density))
        return VesselState(state.area, state.flow * attenuation)

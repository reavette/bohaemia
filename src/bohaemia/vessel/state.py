"""Conserved state variables for a one-dimensional vessel."""

from dataclasses import dataclass

from bohaemia._validation import require_finite


@dataclass(frozen=True, slots=True)
class VesselState:
    """Local cross-sectional area in m² and signed volumetric flow in m³/s."""

    area: float
    flow: float

    def __post_init__(self) -> None:
        """Require a positive area and finite flow."""
        require_finite(area=self.area, positive=True)
        require_finite(flow=self.flow)

    @property
    def velocity(self) -> float:
        """Return cross-sectional mean axial velocity in m/s."""
        return self.flow / self.area

"""Conserved variables for a one-dimensional vessel."""

from dataclasses import dataclass
from math import isfinite


@dataclass(frozen=True, slots=True)
class VesselState:
    """Local cross-sectional area in m² and signed volumetric flow in m³/s."""

    area: float
    flow: float

    def __post_init__(self) -> None:
        """Require a positive area and finite flow."""
        if not isfinite(self.area) or self.area <= 0:
            msg = 'area must be finite and positive'
            raise ValueError(msg)
        if not isfinite(self.flow):
            msg = 'flow must be finite'
            raise ValueError(msg)

    @property
    def velocity(self) -> float:
        """Return cross-sectional mean axial velocity in m/s."""
        return self.flow / self.area

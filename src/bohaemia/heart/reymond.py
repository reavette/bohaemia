"""Flow-dependent ventricular pressure and coronary modulation for Reymond's model."""

from dataclasses import dataclass
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.boundary_conditions.windkessel import WindkesselOutlet

if TYPE_CHECKING:
    from collections.abc import Callable


@dataclass(frozen=True, slots=True)
class ReymondVentricle:
    """Isovolumic elastance and the series resistance of Eqs. (17–20)."""  # noqa: RUF002

    elastance: Callable[[float], float]
    dead_volume: float
    filling_pressure: float
    filling_resistance: float
    resistance_coefficient: float

    def __post_init__(self) -> None:
        """Validate the chamber and flow resistance parameters in SI."""
        require_finite(dead_volume=self.dead_volume, filling_pressure=self.filling_pressure)
        require_finite(filling_resistance=self.filling_resistance, positive=True)
        require_finite(resistance_coefficient=self.resistance_coefficient)
        if self.resistance_coefficient < 0:
            msg = 'resistance_coefficient must be non-negative'
            raise ValueError(msg)

    def pressure(self, time: float, volume: float) -> float:
        """Return the pressure upstream of the ventricle's internal resistance."""
        return self.elastance(time) * (volume - self.dead_volume)

    def filling_flow(self, time: float, volume: float) -> float:
        """Return the unidirectional inflow from the venous pressure reservoir."""
        pressure = self.pressure(time, volume)
        return max(0.0, (self.filling_pressure - pressure) / self.filling_resistance)

    def pressure_drop_coefficients(self, time: float, volume: float) -> tuple[float, float]:
        """Return chamber pressure and the proportional ejection resistance."""
        pressure = self.pressure(time, volume)
        return pressure, self.resistance_coefficient * max(0.0, pressure)


@dataclass(frozen=True, slots=True)
class CoronaryModulation:
    """Scale a coronary vessel's distensibility and outlet parameters at a stage."""

    distensibility_fraction: float
    compliance_fraction: float
    resistance_fraction: float
    ventricular_scale: float

    def __post_init__(self) -> None:
        """Require positive resulting compliance and resistance throughout the beat."""
        for value in (self.distensibility_fraction, self.compliance_fraction):
            if not 0 <= value < 1:
                msg = 'coronary modulation fractions must preserve positive area compliance'
                raise ValueError(msg)
        if not 0 < self.ventricular_scale <= 1:
            msg = 'ventricular_scale must lie in (0, 1]'
            raise ValueError(msg)
        require_finite(resistance_fraction=self.resistance_fraction)
        if self.resistance_fraction < 0:
            msg = 'resistance_fraction must be non-negative'
            raise ValueError(msg)

    def _scaled_elastance(self, elastance_fraction: float) -> float:
        if not 0 <= elastance_fraction <= 1:
            msg = 'elastance_fraction must lie between zero and one'
            raise ValueError(msg)
        return self.ventricular_scale * elastance_fraction

    def distensibility(self, reference: float, elastance_fraction: float) -> float:
        """Recover the local wall distensibility from the reference value."""
        return reference * (
            1 - self.distensibility_fraction * self._scaled_elastance(elastance_fraction)
        )

    def outlet(self, reference: WindkesselOutlet, elastance_fraction: float) -> WindkesselOutlet:
        """Resolve instantaneous outlet coefficients while preserving the reference R₂/R₁."""
        level = self._scaled_elastance(elastance_fraction)
        factor = 1 + self.resistance_fraction * level
        return WindkesselOutlet(
            reference.proximal_resistance * factor,
            reference.distal_resistance * factor,
            reference.compliance * (1 - self.compliance_fraction * level),
            reference.distal_pressure,
        )


@dataclass(frozen=True, slots=True)
class CoronaryDrive:
    """Published coronary parameter changes driven by normalised ventricular elastance."""

    modulation: CoronaryModulation
    normalised_elastance: Callable[[float], float]

    def distensibility(self, reference: float, time: float) -> float:
        """Return the instantaneous distensibility for the supplied beat phase."""
        return self.modulation.distensibility(reference, self.normalised_elastance(time))

    def load(self, reference: WindkesselOutlet, time: float) -> WindkesselOutlet:
        """Return the instantaneous Windkessel at the supplied beat phase."""
        return self.modulation.outlet(reference, self.normalised_elastance(time))

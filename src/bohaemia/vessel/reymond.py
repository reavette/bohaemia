"""Reymond's Langewouters elastic law and Holenstein creep states in SI."""

from dataclasses import dataclass
from math import atan, expm1, sqrt
from typing import Self

from bohaemia._validation import require_finite

_MMHG_PA = 133.322
_COMPLIANCE_FLOOR = 0.4
_COMPLIANCE_HEIGHT = 5.0
_COMPLIANCE_PEAK_PA = 20 * _MMHG_PA
_COMPLIANCE_WIDTH_PA = 30 * _MMHG_PA
_FAST_SECONDS = 0.00081
_SLOW_SECONDS = 0.41
_ROOT_STEPS = 70


@dataclass(frozen=True, slots=True)
class HolensteinHistory:
    """Exponentially weighted elastic areas for the two terms of the creep kernel."""

    fast_area: float
    slow_area: float

    @classmethod
    def equilibrium(cls, elastic_area: float) -> Self:
        """Represent constant elastic area before the beginning of the run."""
        require_finite(elastic_area=elastic_area, positive=True)
        return cls(elastic_area, elastic_area)

    def rates(self, elastic_area: float) -> tuple[float, float]:
        """Return the derivatives to use at a coupled time integration stage."""
        require_finite(elastic_area=elastic_area, positive=True)
        return (
            (elastic_area - self.fast_area) / _FAST_SECONDS,
            (elastic_area - self.slow_area) / _SLOW_SECONDS,
        )

    def advance_constant(self, elastic_area: float, duration: float) -> HolensteinHistory:
        """Evaluate the exact update under constant elastic area."""
        require_finite(elastic_area=elastic_area, duration=duration, positive=True)
        return HolensteinHistory(
            self.fast_area - expm1(-duration / _FAST_SECONDS) * (elastic_area - self.fast_area),
            self.slow_area - expm1(-duration / _SLOW_SECONDS) * (elastic_area - self.slow_area),
        )


@dataclass(frozen=True, slots=True)
class ReymondWall:
    """Pressure and area relations at fixed local wall history.

    Pressures are transmural. Reference distensibility is in inverse Pa and the
    Holenstein creep coefficient is dimensionless.
    """

    reference_area: float
    reference_pressure: float
    reference_distensibility: float
    density: float
    creep_coefficient: float

    def __post_init__(self) -> None:
        """Validate the reference and creep parameters."""
        require_finite(
            reference_area=self.reference_area,
            reference_distensibility=self.reference_distensibility,
            density=self.density,
            positive=True,
        )
        require_finite(
            reference_pressure=self.reference_pressure, creep_coefficient=self.creep_coefficient
        )
        if self.creep_coefficient < 0:
            msg = 'creep_coefficient must be non-negative'
            raise ValueError(msg)

    @property
    def compliance_scale(self) -> float:
        """Scale the pressure dependence by the local reference geometry."""
        return self.reference_area * self.reference_distensibility

    @property
    def maximum_compliance(self) -> float:
        """Return the upper bound on area compliance from the pressure law."""
        return self.compliance_scale * (_COMPLIANCE_FLOOR + _COMPLIANCE_HEIGHT)

    def _elastic_area(self, pressure: float) -> float:
        current = (pressure - _COMPLIANCE_PEAK_PA) / _COMPLIANCE_WIDTH_PA
        reference = (self.reference_pressure - _COMPLIANCE_PEAK_PA) / _COMPLIANCE_WIDTH_PA
        integral = _COMPLIANCE_FLOOR * (pressure - self.reference_pressure) + (
            _COMPLIANCE_HEIGHT * _COMPLIANCE_WIDTH_PA * (atan(current) - atan(reference))
        )
        return self.reference_area + self.compliance_scale * integral

    def elastic_area(self, pressure: float) -> float:
        """Integrate the published elastic compliance from the reference pressure."""
        require_finite(pressure=pressure)
        area = self._elastic_area(pressure)
        require_finite(elastic_area=area, positive=True)
        return area

    def compliance(self, pressure: float) -> float:
        """Return the derivative of elastic area with respect to pressure."""
        ratio = (pressure - _COMPLIANCE_PEAK_PA) / _COMPLIANCE_WIDTH_PA
        return self.compliance_scale * (
            _COMPLIANCE_FLOOR + _COMPLIANCE_HEIGHT / (1 + ratio * ratio)
        )

    def creep_area(self, history: HolensteinHistory) -> float:
        """Return the signed additive area from the derivative of the creep kernel."""
        return self.creep_coefficient * (history.fast_area - history.slow_area)

    def history_stage(
        self, area: float, predictor: HolensteinHistory, diagonal: float
    ) -> tuple[HolensteinHistory, tuple[float, float]]:
        """Solve the local implicit creep stage at fixed total lumen area."""
        require_finite(area=area, positive=True)
        require_finite(diagonal=diagonal)
        if diagonal < 0:
            msg = 'wall memory stage diagonal must be non-negative'
            raise ValueError(msg)
        fast_weight = diagonal / (_FAST_SECONDS + diagonal)
        slow_weight = diagonal / (_SLOW_SECONDS + diagonal)
        fast_predictor = (1 - fast_weight) * predictor.fast_area
        slow_predictor = (1 - slow_weight) * predictor.slow_area
        elastic = (area - self.creep_coefficient * (fast_predictor - slow_predictor)) / (
            1 + self.creep_coefficient * (fast_weight - slow_weight)
        )
        history = HolensteinHistory(
            fast_predictor + fast_weight * elastic,
            slow_predictor + slow_weight * elastic,
        )
        return history, history.rates(elastic)

    def pressure(self, area: float, history: HolensteinHistory) -> float:
        """Invert total area to recover pressure with history held fixed."""
        require_finite(area=area, positive=True)
        elastic = area - self.creep_area(history)
        require_finite(elastic_area=elastic, positive=True)
        change = (elastic - self.reference_area) / self.compliance_scale
        lower, upper = sorted(
            (
                self.reference_pressure + change / _COMPLIANCE_FLOOR,
                self.reference_pressure + change / (_COMPLIANCE_FLOOR + _COMPLIANCE_HEIGHT),
            )
        )
        pressure = (lower + upper) / 2
        for _ in range(_ROOT_STEPS):
            residual = self._elastic_area(pressure) - elastic
            if abs(residual) <= 1e-14 * max(elastic, self.reference_area):
                return pressure
            if residual > 0:
                upper = pressure
            else:
                lower = pressure
            candidate = pressure - residual / self.compliance(pressure)
            pressure = candidate if lower < candidate < upper else (lower + upper) / 2
        msg = 'Reymond pressure inversion did not converge'
        raise ValueError(msg)

    def wave_speed(self, area: float, history: HolensteinHistory) -> float:
        """Return the local wave speed with wall history frozen."""
        pressure = self.pressure(area, history)
        return sqrt(area / (self.density * self.compliance(pressure)))

"""Reymond's Langewouters elastic law and Holenstein creep states in SI."""

from dataclasses import dataclass
from math import atan, exp, expm1, fsum, log, log1p, sqrt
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
_LOG_RATE_MIDPOINT = -(log(_FAST_SECONDS) + log(_SLOW_SECONDS)) / 2
_LOG_RATE_RADIUS = log(_SLOW_SECONDS / _FAST_SECONDS) / 2
_GAUSS_LEGENDRE = (
    (0.095012509838, 0.189450610455),
    (0.281603550779, 0.182603415045),
    (0.458016777657, 0.169156519395),
    (0.617876244403, 0.149595988817),
    (0.755404408355, 0.124628971256),
    (0.865631202388, 0.095158511682),
    (0.944575023073, 0.062253523939),
    (0.989400934992, 0.027152459412),
)
RELAXATION_SPECTRUM = tuple(
    (exp(_LOG_RATE_MIDPOINT + sign * point * _LOG_RATE_RADIUS), weight * _LOG_RATE_RADIUS)
    for sign in (-1, 1)
    for point, weight in _GAUSS_LEGENDRE
)


@dataclass(frozen=True, slots=True)
class HolensteinHistory:
    """Elastic area history on a quadrature of the logarithmic relaxation spectrum."""

    areas: tuple[float, ...]

    def __post_init__(self) -> None:
        """Require one filtered area per quadrature rate."""
        if len(self.areas) != len(RELAXATION_SPECTRUM):
            msg = 'wall memory requires one area per relaxation rate'
            raise ValueError(msg)

    @classmethod
    def equilibrium(cls, elastic_area: float) -> Self:
        """Represent constant elastic area before the beginning of the run."""
        require_finite(elastic_area=elastic_area, positive=True)
        return cls((elastic_area,) * len(RELAXATION_SPECTRUM))

    def rates(self, elastic_area: float) -> tuple[float, ...]:
        """Return the derivatives to use at a coupled time integration stage."""
        require_finite(elastic_area=elastic_area, positive=True)
        return tuple(
            rate * (elastic_area - area)
            for area, (rate, _) in zip(self.areas, RELAXATION_SPECTRUM, strict=True)
        )

    def advance_constant(self, elastic_area: float, duration: float) -> HolensteinHistory:
        """Evaluate the exact update under constant elastic area."""
        require_finite(elastic_area=elastic_area, duration=duration, positive=True)
        return HolensteinHistory(
            tuple(
                area - expm1(-rate * duration) * (elastic_area - area)
                for area, (rate, _) in zip(self.areas, RELAXATION_SPECTRUM, strict=True)
            )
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

    def compliance_bound(self, lower: float, upper: float) -> float:
        """Return the largest compliance on the given transmural pressure interval."""
        return self.compliance(min(upper, max(lower, _COMPLIANCE_PEAK_PA)))

    def integrated_elastic_area(self, pressure: float) -> float:
        """Return the integral of elastic area from reference to transmural pressure."""
        dp = pressure - self.reference_pressure
        current = (pressure - _COMPLIANCE_PEAK_PA) / _COMPLIANCE_WIDTH_PA
        reference = (self.reference_pressure - _COMPLIANCE_PEAK_PA) / _COMPLIANCE_WIDTH_PA
        current_primitive = current * atan(current) - 0.5 * log1p(current * current)
        reference_angle = atan(reference)
        reference_primitive = reference * reference_angle - 0.5 * log1p(reference * reference)
        integral = _COMPLIANCE_WIDTH_PA * (current_primitive - reference_primitive)
        return self.reference_area * dp + self.compliance_scale * (
            _COMPLIANCE_FLOOR * dp * dp / 2
            + _COMPLIANCE_HEIGHT * _COMPLIANCE_WIDTH_PA * (integral - dp * reference_angle)
        )

    def creep_area(self, history: HolensteinHistory) -> float:
        """Return the creep contribution relative to the measured reference area."""
        return self.creep_coefficient * fsum(
            weight * (area - self.reference_area)
            for area, (_, weight) in zip(history.areas, RELAXATION_SPECTRUM, strict=True)
        )

    def history_stage(
        self, area: float, predictor: HolensteinHistory, diagonal: float
    ) -> tuple[HolensteinHistory, tuple[float, ...]]:
        """Solve the local implicit creep stage at fixed total lumen area."""
        require_finite(area=area, positive=True)
        require_finite(diagonal=diagonal)
        if diagonal < 0:
            msg = 'wall memory stage diagonal must be non-negative'
            raise ValueError(msg)
        weighted = []
        for value, (rate, weight) in zip(predictor.areas, RELAXATION_SPECTRUM, strict=True):
            decay = 1 / (1 + diagonal * rate)
            constant = decay * (value - self.reference_area)
            weighted.append((constant, 1 - decay, weight))
        offset = self.creep_coefficient * fsum(value * weight for value, _, weight in weighted)
        slope = self.creep_coefficient * fsum(factor * weight for _, factor, weight in weighted)
        elastic_change = (area - self.reference_area - offset) / (1 + slope)
        elastic = self.reference_area + elastic_change
        history = HolensteinHistory(
            tuple(
                self.reference_area + value + factor * elastic_change
                for value, factor, _ in weighted
            )
        )
        return history, history.rates(elastic)

    def pressure(self, area: float, history: HolensteinHistory) -> float:
        """Invert total area to recover pressure with history held fixed."""
        require_finite(area=area, positive=True)
        return self.pressure_from_elastic_area(area - self.creep_area(history))

    def pressure_from_elastic_area(self, elastic: float) -> float:
        """Invert the monotone elastic relation without a history evaluation."""
        require_finite(elastic_area=elastic, positive=True)
        change = (elastic - self.reference_area) / self.compliance_scale
        lower, upper = sorted(
            (
                self.reference_pressure + change / _COMPLIANCE_FLOOR,
                self.reference_pressure + change / (_COMPLIANCE_FLOOR + _COMPLIANCE_HEIGHT),
            )
        )
        pressure = self.reference_pressure + (elastic - self.reference_area) / self.compliance(
            self.reference_pressure
        )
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

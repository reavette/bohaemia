"""Constitutive laws for elastic wave propagation and wall viscosity."""

from dataclasses import dataclass, field
from math import exp, expm1, isfinite, log, log1p, sqrt
from sys import float_info
from typing import TYPE_CHECKING, ClassVar

from bohaemia._validation import require_finite

if TYPE_CHECKING:
    from collections.abc import Callable

    from bohaemia.vessel.reymond import ReymondWall

_LOCAL_CHARACTERISTIC_INTERVAL_PA = 500
_LOCAL_CHARACTERISTIC_MINIMUM_OFFSET_PA = -3000

_LOG1P_MAX_RELATIVE_OFFSET = 0.5
_QUADRATURE_RELATIVE_TOLERANCE = 1e-12
_QUADRATURE_ABSOLUTE_TOLERANCE = 1e-14
_QUADRATURE_MAX_DEPTH = 32
_BASE_STRAIN_STIFFENING = 0.5
_STRAIN_STIFFENING_LENGTH = 0.004  # m


def _log_area_ratio(area: float, reference: float) -> float:
    require_finite(area=area, positive=True)
    ratio = area / reference
    if abs(ratio - 1) <= _LOG1P_MAX_RELATIVE_OFFSET:
        return log1p((area - reference) / reference)
    if ratio > 0 and isfinite(ratio):
        return log(ratio)
    return log(area) - log(reference)


def _area_from_log_ratio(reference: float, log_ratio: float) -> float:
    if abs(log_ratio) < 1:
        return reference + reference * expm1(log_ratio)
    return exp(log(reference) + log_ratio)


def estimate_strain_stiffening(reference_diameter: float) -> float:
    """Estimate dimensionless alpha from the full diastolic lumen diameter in metres.

    Use the inverse-diameter relation of Reavette et al. (2020), Eq. 10,
    with a length coefficient of 0.004 m.
    """
    require_finite(reference_diameter=reference_diameter, positive=True)
    alpha = _BASE_STRAIN_STIFFENING + _STRAIN_STIFFENING_LENGTH / reference_diameter
    require_finite(alpha=alpha)
    return alpha


def _integrate_unit_interval(function: Callable[[float], float]) -> float:
    """Integrate a nonnegative, normalised integrand by adaptive Simpson quadrature."""

    def integrate(
        left: float, right: float, samples: tuple[float, float, float], depth: int
    ) -> float:
        first, centre, last = samples
        middle = (left + right) / 2
        span = right - left
        quarter = function((left + middle) / 2)
        three_quarters = function((middle + right) / 2)
        coarse = span / 6 * (first + 4 * centre + last)
        refined = span / 12 * (first + 4 * quarter + 2 * centre + 4 * three_quarters + last)
        correction = (refined - coarse) / 15
        tolerance = _QUADRATURE_RELATIVE_TOLERANCE * refined + _QUADRATURE_ABSOLUTE_TOLERANCE * span
        if abs(correction) <= tolerance:
            return refined + correction
        if depth == 0:
            msg = 'pressure flux quadrature did not converge'
            raise ArithmeticError(msg)
        return integrate(left, middle, (first, quarter, centre), depth - 1) + integrate(
            middle,
            right,
            (centre, three_quarters, last),
            depth - 1,
        )

    return integrate(0, 1, (function(0), function(0.5), function(1)), _QUADRATURE_MAX_DEPTH)


@dataclass(frozen=True, slots=True)
class ExponentialWaveSpeedWallLaw:
    """Exponential wave-speed wall law with optional Kelvin-Voigt wall viscosity.

    Reference area, pressure, wave speed and density use SI units.
    The dimensionless parameter alpha controls strain stiffening.
    The coefficient gamma scales the viscous pressure and is in Pa·s/m.
    Its domain is positive area with ``1 - alpha * log(area / reference_area) > 0``.
    """

    reference_area: float
    reference_pressure: float
    reference_wave_speed: float
    density: float
    alpha: float = _BASE_STRAIN_STIFFENING
    gamma: float = 0.0
    _pressure_scale: float = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        """Validate the reference state and compute the pressure scale."""
        require_finite(
            reference_area=self.reference_area,
            reference_wave_speed=self.reference_wave_speed,
            density=self.density,
            positive=True,
        )
        require_finite(
            reference_pressure=self.reference_pressure, alpha=self.alpha, gamma=self.gamma
        )
        if self.gamma < 0:
            msg = 'gamma must be non-negative'
            raise ValueError(msg)
        pressure_scale = self.density * self.reference_wave_speed * self.reference_wave_speed
        require_finite(pressure_scale=pressure_scale, positive=True)
        object.__setattr__(self, '_pressure_scale', pressure_scale)

    def _area_coordinates(self, area: float) -> tuple[float, float]:
        log_ratio = _log_area_ratio(area, self.reference_area)
        kappa_offset = -self.alpha * log_ratio
        if kappa_offset <= -1 or not isfinite(kappa_offset):
            msg = 'area must give a finite, positive kappa in the wall model'
            raise ValueError(msg)
        return log_ratio, kappa_offset

    def _area_from_log_ratio(self, log_ratio: float) -> float:
        area = _area_from_log_ratio(self.reference_area, log_ratio)
        self._area_coordinates(area)
        return area

    def pressure(self, area: float) -> float:
        """Return elastic pressure in Pa for an area in m²."""
        log_ratio, kappa_offset = self._area_coordinates(area)
        if kappa_offset:
            # The quotient tends to one as alpha tends to zero.
            log_ratio *= log1p(kappa_offset) / kappa_offset
        return self.reference_pressure + self._pressure_scale * log_ratio

    def viscous_pressure(self, area: float, *, area_rate: float) -> float:
        """Return the Kelvin-Voigt pressure in Pa for an area rate in m²/s."""
        self._area_coordinates(area)
        require_finite(area_rate=area_rate)
        pressure = self.gamma / sqrt(area) * area_rate
        require_finite(viscous_pressure=pressure)
        return pressure

    def area(self, pressure: float) -> float:
        """Return the area in m² for an elastic pressure in Pa."""
        require_finite(pressure=pressure)

        scaled_pressure = (pressure - self.reference_pressure) / self._pressure_scale
        exponent = -self.alpha * scaled_pressure
        msg = 'pressure is outside the representable area range'
        if not isfinite(scaled_pressure) or not isfinite(exponent):
            raise ValueError(msg)

        log_ratio = scaled_pressure
        try:
            if exponent:
                kappa_offset = expm1(exponent)
                if kappa_offset == -1:
                    raise ValueError(msg)
                log_ratio *= kappa_offset / exponent
            return self._area_from_log_ratio(log_ratio)
        except OverflowError as error:
            raise ValueError(msg) from error

    def pressure_derivative(self, area: float) -> float:
        """Return the pressure derivative with respect to area in Pa/m²."""
        _, kappa_offset = self._area_coordinates(area)
        kappa = 1 + kappa_offset
        denominator = area * kappa
        if denominator > 0 and isfinite(denominator):
            return self._pressure_scale / denominator
        return self._pressure_scale / area / kappa

    def wave_speed(self, area: float) -> float:
        """Return elastic wave speed in m/s for an area in m²."""
        _, kappa_offset = self._area_coordinates(area)
        return self.reference_wave_speed / sqrt(1 + kappa_offset)

    def pressure_flux_primitive(self, area: float) -> float:
        """Integrate squared wave speed from the reference area in m⁴/s²."""
        log_ratio, kappa_offset = self._area_coordinates(area)
        speed = self.reference_wave_speed
        if abs(kappa_offset) <= float_info.epsilon / 2:
            return (area - self.reference_area) * speed * speed

        # Integrate in log(kappa) to absorb 1/kappa into the change of variable.
        # Normalising by the larger endpoint keeps the area integrand in [0, 1].
        log_kappa = log1p(kappa_offset)
        max_area = max(area, self.reference_area)
        max_log_ratio = max(0, log_ratio)

        def normalised_area(fraction: float) -> float:
            if fraction == 0:
                return self.reference_area / max_area
            if fraction == 1:
                return area / max_area
            log_area_ratio = log_ratio * (expm1(fraction * log_kappa) / kappa_offset)
            return exp(log_area_ratio - max_log_ratio)

        integral_scale = log_ratio * (log_kappa / kappa_offset)
        area_integral = max_area * (integral_scale * _integrate_unit_interval(normalised_area))
        return area_integral * speed * speed

    def characteristic_integral(self, area: float) -> float:
        """Integrate wave speed divided by area from the reference area in m/s."""
        log_ratio, kappa_offset = self._area_coordinates(area)
        scale = 2 / (1 + sqrt(1 + kappa_offset))
        return self.reference_wave_speed * (scale * log_ratio)

    def area_from_characteristic_integral(self, integral: float) -> float:
        """Invert the characteristic integral in m/s to recover area in m²."""
        scaled_integral = integral / self.reference_wave_speed
        half_alpha_z = self.alpha * scaled_integral / 2
        if not isfinite(scaled_integral) or not isfinite(half_alpha_z) or half_alpha_z >= 1:
            msg = 'characteristic integral is outside the admissible wall domain'
            raise ValueError(msg)

        # The inverse requires sqrt(kappa) = 1 - alpha * z / 2 to stay positive.
        log_ratio = scaled_integral * (1 - half_alpha_z / 2)
        try:
            return self._area_from_log_ratio(log_ratio)
        except (OverflowError, ValueError) as error:
            msg = 'characteristic integral is outside the representable area range'
            raise ValueError(msg) from error


@dataclass(frozen=True, slots=True)
class SquareRootWallLaw:
    """Elastic square-root pressure-area law expressed at a finite reference state in SI."""

    reference_area: float
    reference_pressure: float
    reference_wave_speed: float
    density: float
    gamma: ClassVar[float] = 0.0
    _pressure_scale: float = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        """Validate the reference pressure and positive material and geometric scales."""
        require_finite(
            reference_area=self.reference_area,
            reference_wave_speed=self.reference_wave_speed,
            density=self.density,
            positive=True,
        )
        require_finite(reference_pressure=self.reference_pressure)
        scale = self.density * self.reference_wave_speed * self.reference_wave_speed
        require_finite(pressure_scale=scale, positive=True)
        object.__setattr__(self, '_pressure_scale', scale)

    def pressure(self, area: float) -> float:
        """Return gauge pressure in Pa for an area in m²."""
        ratio = _log_area_ratio(area, self.reference_area)
        pressure = self.reference_pressure + self._pressure_scale * (2 * expm1(ratio / 2))
        require_finite(pressure=pressure)
        return pressure

    def viscous_pressure(self, area: float, *, area_rate: float) -> float:
        """Return the zero viscous pressure of the elastic wall."""
        require_finite(area=area, positive=True)
        require_finite(area_rate=area_rate)
        return 0.0

    def area(self, pressure: float) -> float:
        """Invert gauge pressure to recover area in m²."""
        require_finite(pressure=pressure)
        offset = (pressure - self.reference_pressure) / self._pressure_scale / 2
        return self._invert(offset, power=2, quantity='pressure')

    def pressure_derivative(self, area: float) -> float:
        """Return the pressure derivative with respect to area in Pa/m²."""
        require_finite(area=area, positive=True)
        derivative = self._pressure_scale / sqrt(area) / sqrt(self.reference_area)
        require_finite(pressure_derivative=derivative, positive=True)
        return derivative

    def wave_speed(self, area: float) -> float:
        """Return elastic wave speed in m/s for an area in m²."""
        speed = self.reference_wave_speed * exp(_log_area_ratio(area, self.reference_area) / 4)
        require_finite(wave_speed=speed, positive=True)
        return speed

    def pressure_flux_primitive(self, area: float) -> float:
        """Integrate squared wave speed from the reference area in m⁴/s²."""
        ratio = exp(_log_area_ratio(area, self.reference_area) / 2)
        # Factor the difference of cubes so the flux stays accurate near the reference area.
        scaled = (area - self.reference_area) * (2 / 3) * (ratio + 1 / (1 + ratio))
        flux = scaled * self.reference_wave_speed * self.reference_wave_speed
        require_finite(pressure_flux=flux)
        return flux

    def characteristic_integral(self, area: float) -> float:
        """Integrate wave speed divided by area from the reference area in m/s."""
        ratio = _log_area_ratio(area, self.reference_area)
        integral = self.reference_wave_speed * (4 * expm1(ratio / 4))
        require_finite(characteristic_integral=integral)
        return integral

    def area_from_characteristic_integral(self, integral: float) -> float:
        """Invert the characteristic integral in m/s to recover area in m²."""
        return self._invert(
            integral / self.reference_wave_speed / 4, power=4, quantity='characteristic integral'
        )

    def _invert(self, offset: float, *, power: int, quantity: str) -> float:
        msg = f'{quantity} is outside the representable area range'
        if not isfinite(offset) or offset <= -1:
            raise ValueError(msg)
        try:
            area = _area_from_log_ratio(self.reference_area, power * log1p(offset))
        except OverflowError as error:
            raise ValueError(msg) from error
        if area <= 0:
            raise ValueError(msg)
        return area


@dataclass(frozen=True, slots=True)
class ReymondElasticWallLaw:
    """Reymond's pressure-area relation with memory held fixed during a flux solve."""

    material: ReymondWall
    external_pressure: float = 0.0
    creep_area: float = 0.0
    gamma: ClassVar[float] = 0.0

    def __post_init__(self) -> None:
        """Require finite pressure surrounding the vessel."""
        require_finite(external_pressure=self.external_pressure, creep_area=self.creep_area)
        require_finite(reference_area=self.reference_area, positive=True)

    @property
    def reference_area(self) -> float:
        """Return the area at the reference pressure."""
        return self.material.reference_area + self.creep_area

    @property
    def reference_pressure(self) -> float:
        """Return the luminal reference pressure."""
        return self.material.reference_pressure + self.external_pressure

    @property
    def reference_wave_speed(self) -> float:
        """Return the wave speed at the reference area."""
        return self.wave_speed(self.reference_area)

    @property
    def density(self) -> float:
        """Return the blood density."""
        return self.material.density

    def area(self, pressure: float) -> float:
        """Compute the elastic area at the specified pressure."""
        area = self.material.elastic_area(pressure - self.external_pressure) + self.creep_area
        require_finite(area=area, positive=True)
        return area

    def pressure(self, area: float) -> float:
        """Recover luminal pressure for a fixed accumulated creep area."""
        require_finite(area=area, positive=True)
        return self.material.pressure_from_elastic_area(area - self.creep_area) + (
            self.external_pressure
        )

    def pressure_derivative(self, area: float) -> float:
        """Return the local inverse area compliance."""
        return 1 / self.material.compliance(self.pressure(area) - self.external_pressure)

    def wave_speed(self, area: float) -> float:
        """Return the speed of elastic waves."""
        return sqrt(area / self.density * self.pressure_derivative(area))

    def viscous_pressure(self, area: float, *, area_rate: float) -> float:
        """Return zero viscous pressure for the elastic control."""
        require_finite(area=area, area_rate=area_rate)
        return 0.0

    def pressure_flux_primitive(self, area: float) -> float:
        """Integrate the pressure flux using pressure as the integration variable."""
        return self.pressure_flux_at_pressure(self.pressure(area))

    def pressure_flux_at_pressure(self, luminal_pressure: float) -> float:
        """Return the pressure primitive at an already resolved luminal pressure."""
        pressure = luminal_pressure - self.external_pressure
        return (
            self.material.integrated_elastic_area(pressure)
            + self.creep_area * (pressure - self.material.reference_pressure)
        ) / self.density

    def characteristic_integral(self, area: float) -> float:
        """Integrate elastic wave speed divided by area from the reference area."""
        require_finite(area=area, positive=True)
        if area >= self.reference_area / 4:
            return self.characteristic_at_pressure(self.pressure(area))
        root = sqrt(self.reference_area)
        increment = sqrt(area) - root
        integral = _integrate_unit_interval(
            lambda fraction: sqrt(
                self.pressure_derivative((root + increment * fraction) ** 2) / self.density
            )
        )
        return 2 * increment * integral

    def characteristic_at_pressure(self, pressure: float) -> float:
        """Evaluate the characteristic integral using pressure as the coordinate."""
        return self.characteristic_change(self.reference_pressure, pressure)

    def characteristic_change(self, start: float, end: float) -> float:
        """Integrate a characteristic directly between two luminal pressures."""
        reference = start - self.external_pressure
        increment = end - start
        if (
            abs(increment) <= _LOCAL_CHARACTERISTIC_INTERVAL_PA
            and min(start, end) >= self.reference_pressure + _LOCAL_CHARACTERISTIC_MINIMUM_OFFSET_PA
        ):
            midpoint = reference + increment / 2
            width = increment / 2
            return width * (
                0.6521451548625461
                * (
                    self._characteristic_derivative(midpoint - 0.3399810435848563 * width)
                    + self._characteristic_derivative(midpoint + 0.3399810435848563 * width)
                )
                + 0.3478548451374539
                * (
                    self._characteristic_derivative(midpoint - 0.8611363115940526 * width)
                    + self._characteristic_derivative(midpoint + 0.8611363115940526 * width)
                )
            )
        integral = _integrate_unit_interval(
            lambda fraction: self._characteristic_derivative(reference + increment * fraction)
        )
        return increment * integral

    def speed_at_pressure(self, area: float, luminal_pressure: float) -> float:
        """Return the characteristic speed at a consistent area and luminal pressure."""
        compliance = self.material.compliance(luminal_pressure - self.external_pressure)
        return sqrt(area / (self.density * compliance))

    def _characteristic_derivative(self, pressure: float) -> float:
        area = self.material.elastic_area(pressure) + self.creep_area
        return sqrt(self.material.compliance(pressure) / (self.density * area))

    def area_from_characteristic_integral(self, integral: float) -> float:
        """Invert the monotonically increasing elastic characteristic integral."""
        require_finite(integral=integral)
        if integral == 0:
            return self.reference_area
        # Compliance is bounded above by its peak value at all pressures. This
        # gives an upper bound on the square-root area displacement.
        compliance = self.material.maximum_compliance
        reference = sqrt(self.reference_area)
        bound = reference + integral * sqrt(self.density * compliance) / 2
        lower, upper = sorted((reference, max(sqrt(max(0.0, self.creep_area)), bound)))
        root = (lower + upper) / 2
        for _ in range(70):
            if root in (lower, upper):
                break
            area = root**2
            residual = self.characteristic_integral(area) - integral
            if abs(residual) <= 1e-12 * max(1.0, abs(integral)):
                return area
            if residual < 0:
                lower = root
            else:
                upper = root
            slope = 2 * sqrt(self.pressure_derivative(area) / self.density)
            candidate = root - residual / slope
            root = candidate if lower < candidate < upper else (lower + upper) / 2
        msg = 'characteristic integral is outside the representable Reymond area range'
        raise ValueError(msg)


type WallLaw = ExponentialWaveSpeedWallLaw | SquareRootWallLaw | ReymondElasticWallLaw

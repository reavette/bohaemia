"""Exponential wave-speed wall model from Reavette et al. (2020)."""

from dataclasses import dataclass, field
from math import exp, expm1, isfinite, log, log1p, sqrt

_LOG1P_MAX_RELATIVE_OFFSET = 0.5


@dataclass(frozen=True, slots=True)
class ExponentialWaveSpeedWallLaw:
    """Zero-viscosity component of the exponential wave-speed wall model.

    Reference area, pressure, wave speed and density use SI units.
    The dimensionless parameter alpha controls strain stiffening.
    Its domain is positive area with ``1 - alpha * log(area / reference_area) > 0``.
    """

    reference_area: float
    reference_pressure: float
    reference_wave_speed: float
    density: float
    alpha: float = 0.5
    _pressure_scale: float = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        """Validate the reference state and compute the pressure scale."""
        for name, value in (
            ('reference_area', self.reference_area),
            ('reference_wave_speed', self.reference_wave_speed),
            ('density', self.density),
        ):
            if not isfinite(value) or value <= 0:
                msg = f'{name} must be finite and positive'
                raise ValueError(msg)
        if not isfinite(self.reference_pressure) or not isfinite(self.alpha):
            msg = 'reference_pressure and alpha must be finite'
            raise ValueError(msg)
        pressure_scale = self.density * self.reference_wave_speed * self.reference_wave_speed
        if not isfinite(pressure_scale) or pressure_scale == 0:
            msg = 'density times reference_wave_speed squared must be finite and positive'
            raise ValueError(msg)
        object.__setattr__(self, '_pressure_scale', pressure_scale)

    def _area_coordinates(self, area: float) -> tuple[float, float]:
        if not isfinite(area) or area <= 0:
            msg = 'area must be finite and positive'
            raise ValueError(msg)

        ratio = area / self.reference_area
        if abs(ratio - 1) <= _LOG1P_MAX_RELATIVE_OFFSET:
            log_ratio = log1p((area - self.reference_area) / self.reference_area)
        elif ratio > 0 and isfinite(ratio):
            log_ratio = log(ratio)
        else:
            log_ratio = log(area) - log(self.reference_area)

        kappa_offset = -self.alpha * log_ratio
        if kappa_offset <= -1 or not isfinite(kappa_offset):
            msg = 'area must give a finite, positive kappa in the wall model'
            raise ValueError(msg)
        return log_ratio, kappa_offset

    def _area_from_log_ratio(self, log_ratio: float) -> float:
        if abs(log_ratio) < 1:
            area = self.reference_area + self.reference_area * expm1(log_ratio)
        else:
            area = exp(log(self.reference_area) + log_ratio)
        self._area_coordinates(area)
        return area

    def pressure(self, area: float) -> float:
        """Return elastic pressure in Pa for an area in m²."""
        log_ratio, kappa_offset = self._area_coordinates(area)
        if kappa_offset:
            # The quotient tends to one as alpha tends to zero.
            log_ratio *= log1p(kappa_offset) / kappa_offset
        return self.reference_pressure + self._pressure_scale * log_ratio

    def area(self, pressure: float) -> float:
        """Return the area in m² for an elastic pressure in Pa."""
        if not isfinite(pressure):
            msg = 'pressure must be finite'
            raise ValueError(msg)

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

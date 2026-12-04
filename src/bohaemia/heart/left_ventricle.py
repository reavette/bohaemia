"""Activation and pressure-volume relations for a lumped left ventricle."""

from dataclasses import dataclass, field
from math import exp, log

from bohaemia._periodic import phase_time
from bohaemia._validation import require_finite

_PEAK_SEARCH_STEPS = 80


def _hill_factors(log_power: float) -> tuple[float, float]:
    """Return the rising and falling Hill factors without overflowing a power."""
    small = exp(-abs(log_power))
    large = 1 / (1 + small)
    small *= large
    return (large, small) if log_power >= 0 else (small, large)


@dataclass(frozen=True, slots=True)
class DoubleHillActivation:
    """Periodic double-Hill activation with time scales and period in seconds."""

    period: float
    rise_time: float
    decay_time: float
    rise_exponent: float
    decay_exponent: float
    peak_time: float = field(init=False)
    _tail: float = field(init=False, repr=False)
    _peak: float = field(init=False, repr=False)

    def __post_init__(self) -> None:
        """Validate the beat and normalise its corrected activation to unity."""
        require_finite(
            period=self.period,
            rise_time=self.rise_time,
            decay_time=self.decay_time,
            rise_exponent=self.rise_exponent,
            decay_exponent=self.decay_exponent,
            positive=True,
        )
        tail = self._decay_factors(log(self.period))[1]
        object.__setattr__(self, '_tail', tail)
        lower, upper = 0.0, self.period
        for _ in range(_PEAK_SEARCH_STEPS):
            middle = lower + (upper - lower) / 2
            if middle in (lower, upper):
                break
            log_time = log(middle)
            _, rise_complement = self._rise_factors(log_time)
            decay_complement, decay = self._decay_factors(log_time)
            # The two sides of the derivative condition cross once during the beat.
            if self.rise_exponent * rise_complement * (decay - tail) > (
                self.decay_exponent * decay * decay_complement
            ):
                lower = middle
            else:
                upper = middle
        peak_time = lower + (upper - lower) / 2
        peak = self._unnormalised(peak_time)
        require_finite(activation_peak=peak, positive=True)
        object.__setattr__(self, 'peak_time', peak_time)
        object.__setattr__(self, '_peak', peak)

    def _rise_factors(self, log_time: float) -> tuple[float, float]:
        return _hill_factors(self.rise_exponent * (log_time - log(self.rise_time)))

    def _decay_factors(self, log_time: float) -> tuple[float, float]:
        return _hill_factors(self.decay_exponent * (log_time - log(self.decay_time)))

    def _unnormalised(self, time: float) -> float:
        if time == 0:
            return 0.0
        log_time = log(time)
        rise, _ = self._rise_factors(log_time)
        _, decay = self._decay_factors(log_time)
        return rise * (decay - self._tail)

    def __call__(self, time: float) -> float:
        """Return activation between zero and one at a time in seconds."""
        require_finite(time=time)
        return min(1.0, self._unnormalised(phase_time(time, self.period)) / self._peak)


@dataclass(frozen=True, slots=True)
class LeftVentricle:
    """Blend linear systolic and exponential diastolic pressure-volume relations.

    Use m³ for volume, Pa for pressure, Pa/m³ for elastance and m⁻³ for passive stiffness.
    """

    activation: DoubleHillActivation
    end_systolic_elastance: float
    dead_volume: float
    passive_pressure_scale: float
    passive_stiffness: float

    def __post_init__(self) -> None:
        """Validate the pressure-volume parameters."""
        require_finite(
            end_systolic_elastance=self.end_systolic_elastance,
            passive_pressure_scale=self.passive_pressure_scale,
            positive=True,
        )
        require_finite(dead_volume=self.dead_volume, passive_stiffness=self.passive_stiffness)
        if self.passive_stiffness < 0:
            msg = 'passive_stiffness must be non-negative'
            raise ValueError(msg)

    def _passive_pressure(self, volume: float) -> float:
        require_finite(volume=volume)
        if volume < 0:
            msg = 'volume must be non-negative'
            raise ValueError(msg)
        try:
            pressure = exp(log(self.passive_pressure_scale) + self.passive_stiffness * volume)
        except OverflowError as error:
            msg = 'passive pressure must be finite'
            raise ValueError(msg) from error
        require_finite(passive_pressure=pressure)
        return pressure

    def pressure(self, time: float, volume: float) -> float:
        """Return the chamber pressure in Pa at a given time and volume."""
        activation = self.activation(time)
        passive = self._passive_pressure(volume)
        active = self.end_systolic_elastance * (volume - self.dead_volume)
        pressure = activation * active + (1 - activation) * passive
        require_finite(ventricular_pressure=pressure)
        return pressure

    def pressure_slope(self, time: float, volume: float) -> float:
        """Return the pressure derivative with respect to volume at fixed time in Pa/m³."""
        activation = self.activation(time)
        passive = self._passive_pressure(volume)
        slope = activation * self.end_systolic_elastance + (
            (1 - activation) * self.passive_stiffness * passive
        )
        require_finite(pressure_slope=slope)
        return slope

"""Harmonic velocity and wall shear for periodic Witzig-Womersley flow."""

from cmath import exp, sqrt
from dataclasses import dataclass, field
from math import floor, pi
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._periodic import phase_time
from bohaemia._validation import require_finite

if TYPE_CHECKING:
    from collections.abc import Sequence

_ASYMPTOTIC_THRESHOLD = 34
_ASYMPTOTIC_TERMS = 18
_SERIES_TOLERANCE = 1e-16
_MIN_PHASE_SAMPLES = 4
_SMALL_ARGUMENT = 1e-3


def _scaled_bessel_i(order: int, z: complex) -> complex:
    """Evaluate exp(-z) I₀(z) or exp(-z) I₁(z) on the first-quadrant ray."""
    if abs(z) < _ASYMPTOTIC_THRESHOLD:
        term = 1 + 0j if order == 0 else z / 2
        total = term
        for k in range(1, 150):
            term *= (z * z / 4) / (k * (k + order))
            total += term
            if abs(term) <= _SERIES_TOLERANCE * abs(total):
                break
        return exp(-z) * total

    term = total = 1 + 0j
    for k in range(1, _ASYMPTOTIC_TERMS):
        term *= ((2 * k - 1) ** 2 - 4 * order * order) / (k * 8 * z)
        total += term
    return total / sqrt(2 * pi * z)


@dataclass(frozen=True, slots=True)
class WomersleyMode:
    """Map one positive Fourier mode of volumetric flow to velocity and shear.

    The real signal contribution is the real part of the returned complex
    coefficient multiplied by exp(i ω t). Use one-sided Fourier amplitudes.
    """

    radius: float
    density: float
    dynamic_viscosity: float
    frequency_hz: float
    _argument: complex = field(init=False, repr=False)
    _scaled_i0: complex = field(init=False, repr=False)
    _normalisation: complex = field(init=False, repr=False)
    _shear: complex = field(init=False, repr=False)

    def __post_init__(self) -> None:
        """Resolve the velocity and shear transfer functions for the mode."""
        require_finite(
            radius=self.radius,
            density=self.density,
            dynamic_viscosity=self.dynamic_viscosity,
            frequency_hz=self.frequency_hz,
            positive=True,
        )
        z = self.radius * sqrt(2j * pi * self.frequency_hz * self.density / self.dynamic_viscosity)
        object.__setattr__(self, '_argument', z)
        if abs(z) < _SMALL_ARGUMENT:
            area = pi * self.radius**2
            shear = -4 * self.dynamic_viscosity / (self.radius * area) * (1 + z * z / 24)
            object.__setattr__(self, '_shear', shear)
            object.__setattr__(self, '_normalisation', 2 / area)
            object.__setattr__(self, '_scaled_i0', 1 + 0j)
            return
        i0 = _scaled_bessel_i(0, z)
        ratio = _scaled_bessel_i(1, z) / i0
        normalisation = 1 / (pi * self.radius**2 * (1 - 2 * ratio / z))
        shear = -self.dynamic_viscosity * z / self.radius * ratio * normalisation
        object.__setattr__(self, '_scaled_i0', i0)
        object.__setattr__(self, '_normalisation', normalisation)
        object.__setattr__(self, '_shear', shear)

    def velocity(self, flow: complex, *, radius_fraction: float) -> complex:
        """Return the velocity coefficient at the specified fraction of the radius."""
        if not 0 <= radius_fraction <= 1:
            msg = 'radius_fraction must lie between zero and one'
            raise ValueError(msg)
        if abs(self._argument) < _SMALL_ARGUMENT:
            radius_squared = radius_fraction**2
            return (
                self._normalisation
                * (1 - radius_squared)
                * (1 + self._argument**2 * (3 * radius_squared - 1) / 48)
                * flow
            )
        absolute = self._argument * radius_fraction
        ratio = exp(absolute - self._argument) * _scaled_bessel_i(0, absolute) / self._scaled_i0
        return self._normalisation * (1 - ratio) * flow

    def wall_shear(self, flow: complex) -> complex:
        """Return the signed wall shear coefficient in Pa."""
        return self._shear * flow


def _fft(values: Sequence[complex], *, inverse: bool = False) -> list[complex]:
    size = len(values)
    if size == 1:
        return [values[0]]
    even = _fft(values[::2], inverse=inverse)
    odd = _fft(values[1::2], inverse=inverse)
    sign = 1 if inverse else -1
    pairs = [(value, exp(sign * 2j * pi * k / size) * odd[k]) for k, value in enumerate(even)]
    return [*(a + b for a, b in pairs), *(a - b for a, b in pairs)]


class WomersleySample(NamedTuple):
    """Signed wall shear and cross-sectional integral of squared velocity."""

    shear_pa: float
    momentum_flux_m4_per_s2: float


def _interpolate_periodic(samples: tuple[float, ...], phase: float) -> float:
    position = phase * len(samples)
    index = floor(position)
    fraction = position - index
    previous, left, right, following = (
        samples[(index + offset) % len(samples)] for offset in (-1, 0, 1, 2)
    )
    d_left = (right - previous) / 2
    d_right = (following - left) / 2
    difference = right - left
    return left + fraction * (
        d_left
        + fraction
        * (3 * difference - 2 * d_left - d_right + fraction * (d_left + d_right - 2 * difference))
    )


@dataclass(frozen=True, slots=True)
class WomersleyForcing:
    """Periodic momentum corrections at faces and wall forces averaged over cells."""

    period: float
    origin: float
    face_momentum: tuple[tuple[float, ...], ...]
    cell_force: tuple[tuple[float, ...], ...]
    add_current_drag: bool = False

    def __post_init__(self) -> None:
        """Require equal phase grids, one wall force per cell and one correction per face."""
        require_finite(period=self.period, positive=True)
        require_finite(origin=self.origin)
        samples = (*self.face_momentum, *self.cell_force)
        if (
            not self.cell_force
            or len(self.face_momentum) != len(self.cell_force) + 1
            or len({len(row) for row in samples}) != 1
            or len(samples[0]) < _MIN_PHASE_SAMPLES
        ):
            msg = 'pulsatile wall forcing requires matching phase arrays at all cells and faces'
            raise ValueError(msg)
        for row in samples:
            for value in row:
                require_finite(womersley_sample=value)

    def at(self, time: float) -> tuple[tuple[float, ...], tuple[float, ...]]:
        """Interpolate the previous beat at the current stage's phase."""
        phase = phase_time(time - self.origin, self.period) / self.period
        return (
            tuple(_interpolate_periodic(row, phase) for row in self.face_momentum),
            tuple(_interpolate_periodic(row, phase) for row in self.cell_force),
        )


def periodic_wall_forcing(  # noqa: PLR0913
    flow: Sequence[float],
    *,
    period: float,
    radius: float,
    density: float,
    viscosity: float,
    harmonics: int,
) -> tuple[WomersleySample, ...]:
    """Evaluate Eq. (11–12) on a uniform beat, excluding the repeated endpoint."""  # noqa: RUF002
    require_finite(
        period=period, radius=radius, density=density, viscosity=viscosity, positive=True
    )
    count = len(flow)
    if count < _MIN_PHASE_SAMPLES or count & (count - 1) or not 1 <= harmonics < count // 2:
        msg = 'Womersley forcing requires a power-of-two grid and harmonics below Nyquist'
        raise ValueError(msg)
    coefficients = [value / count for value in _fft(flow)]
    modes = [WomersleyMode(radius, density, viscosity, k / period) for k in range(1, harmonics + 1)]

    def invert(mean: float, positive: list[complex]) -> list[float]:
        negative = [value.conjugate() for value in reversed(positive)]
        zeroes = [0j] * (count - 1 - 2 * harmonics)
        return [row.real for row in _fft([mean, *positive, *zeroes, *negative], inverse=True)]

    coefficients_by_mode = list(zip(modes, coefficients[1 : harmonics + 1], strict=True))
    area = pi * radius**2
    mean_velocity = coefficients[0].real / area
    shear = invert(
        -4 * viscosity * mean_velocity / radius,
        [mode.wall_shear(coefficient) for mode, coefficient in coefficients_by_mode],
    )
    # Composite Simpson integration of 2πr u², including the cross terms
    # between harmonics in the reconstructed velocity.
    radial_intervals = max(32, 2 * harmonics)
    momentum = [0.0] * count
    for i in range(1, radial_intervals):
        fraction = i / radial_intervals
        velocity = invert(
            2 * mean_velocity * (1 - fraction * fraction),
            [
                mode.velocity(coefficient, radius_fraction=fraction)
                for mode, coefficient in coefficients_by_mode
            ],
        )
        weight = (4 if i % 2 else 2) * 2 * area * fraction / (3 * radial_intervals)
        momentum = [old + weight * value**2 for old, value in zip(momentum, velocity, strict=True)]
    return tuple(WomersleySample(*values) for values in zip(shear, momentum, strict=True))

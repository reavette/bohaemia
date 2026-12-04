from dataclasses import replace
from math import e, exp, inf, isfinite, log, nan, pi, sqrt

import pytest

from bohaemia import ExponentialWaveSpeedWallLaw, VesselState


@pytest.fixture
def wall() -> ExponentialWaveSpeedWallLaw:
    """Return the elastic wall of the uniform tube in the pulse chapter."""
    return ExponentialWaveSpeedWallLaw(
        reference_area=pi * 0.01**2,
        reference_pressure=10_000,
        reference_wave_speed=6,
        density=1060,
    )


def test_reference_pressure_and_speed(wall: ExponentialWaveSpeedWallLaw) -> None:
    assert wall.pressure(wall.reference_area) == wall.reference_pressure
    assert wall.area(wall.reference_pressure) == wall.reference_area
    assert wall.wave_speed(wall.reference_area) == wall.reference_wave_speed
    assert wall.pressure_derivative(wall.reference_area) == pytest.approx(
        wall.density * wall.reference_wave_speed**2 / wall.reference_area,
    )


@pytest.mark.parametrize('alpha', [-0.4, 0.0, 0.5, 1.4])
@pytest.mark.parametrize('ratio', [0.75, 1.3])
def test_inverse_derivative_and_speed(
    wall: ExponentialWaveSpeedWallLaw, alpha: float, ratio: float
) -> None:
    law = replace(wall, alpha=alpha)
    area = ratio * law.reference_area
    pressure = law.pressure(area)
    step = law.reference_area * 1e-5
    finite_difference = (law.pressure(area + step) - law.pressure(area - step)) / (2 * step)
    speed_from_pressure = law.reference_wave_speed * exp(
        law.alpha
        * (pressure - law.reference_pressure)
        / (2 * law.density * law.reference_wave_speed**2),
    )

    assert law.area(pressure) == pytest.approx(area, rel=2e-14, abs=0)
    assert law.pressure_derivative(area) == pytest.approx(finite_difference, rel=1e-8)
    assert law.wave_speed(area) == pytest.approx(speed_from_pressure, rel=2e-14)
    assert law.wave_speed(area) ** 2 == pytest.approx(
        area * law.pressure_derivative(area) / law.density,
    )


@pytest.mark.parametrize('alpha', [0.0, -1e-12, 1e-12, 5e-324])
def test_logarithmic_limit(wall: ExponentialWaveSpeedWallLaw, alpha: float) -> None:
    law = replace(wall, alpha=alpha)
    area = 1.4 * law.reference_area
    logarithmic_pressure = law.reference_pressure + law.density * law.reference_wave_speed**2 * log(
        area / law.reference_area,
    )

    assert law.pressure(area) == pytest.approx(logarithmic_pressure, rel=1e-12)
    assert law.area(logarithmic_pressure) == pytest.approx(area, rel=1e-12, abs=0)
    assert law.wave_speed(area) == pytest.approx(law.reference_wave_speed, rel=1e-12)


@pytest.mark.parametrize(('reference_area', 'area'), [(1e-200, 1e200), (1e200, 1e-200)])
def test_logarithmic_limit_with_extreme_area_ratios(
    wall: ExponentialWaveSpeedWallLaw,
    reference_area: float,
    area: float,
) -> None:
    law = replace(wall, reference_area=reference_area, alpha=0)
    assert law.area(law.pressure(area)) == pytest.approx(area, rel=1e-12, abs=0)


def test_derivative_when_the_denominator_overflows(wall: ExponentialWaveSpeedWallLaw) -> None:
    law = replace(wall, reference_area=1e-200, alpha=-0.5)
    area = 1e308
    kappa = 1 - law.alpha * (log(area) - log(law.reference_area))
    expected = law.density * law.reference_wave_speed**2 / area / kappa
    assert law.pressure_derivative(area) == pytest.approx(expected, rel=1e-12, abs=0)


def test_square_root_law_matches_to_quadratic_order(wall: ExponentialWaveSpeedWallLaw) -> None:
    ref_area = wall.reference_area
    pressure_scale = wall.density * wall.reference_wave_speed**2
    beta = 2 * pressure_scale / sqrt(ref_area)

    def beta_pressure(area: float) -> float:
        return wall.reference_pressure + beta * (sqrt(area) - sqrt(ref_area))

    def slopes_and_curvatures(offset: float) -> tuple[float, float, float, float]:
        step = offset * ref_area
        lower, centre, upper = (ref_area - step, ref_area, ref_area + step)
        elastic = [wall.pressure(area) for area in (lower, centre, upper)]
        square_root = [beta_pressure(area) for area in (lower, centre, upper)]
        return (
            (elastic[2] - elastic[0]) / (2 * step),
            (square_root[2] - square_root[0]) / (2 * step),
            (elastic[2] - 2 * elastic[1] + elastic[0]) / step**2,
            (square_root[2] - 2 * square_root[1] + square_root[0]) / step**2,
        )

    assert wall.pressure(ref_area) == beta_pressure(ref_area)
    slope, beta_slope, curvature, beta_curvature = slopes_and_curvatures(1e-3)
    assert slope == pytest.approx(beta_slope, rel=1e-6)
    assert curvature == pytest.approx(beta_curvature, rel=1e-6)

    farther, nearer = (1.04 * ref_area, 1.02 * ref_area)
    farther_difference = wall.pressure(farther) - beta_pressure(farther)
    nearer_difference = wall.pressure(nearer) - beta_pressure(nearer)
    assert farther_difference / nearer_difference == pytest.approx(8, rel=0.05)


@pytest.mark.parametrize('operation', ['pressure', 'pressure_derivative', 'wave_speed'])
@pytest.mark.parametrize('area', [-1.0, 0.0, inf, nan])
def test_rejects_nonpositive_or_nonfinite_area(
    wall: ExponentialWaveSpeedWallLaw,
    operation: str,
    area: float,
) -> None:
    with pytest.raises(ValueError, match='finite and positive'):
        getattr(wall, operation)(area)


@pytest.mark.parametrize('operation', ['pressure', 'pressure_derivative', 'wave_speed'])
@pytest.mark.parametrize(('alpha', 'boundary'), [(1.0, e), (-1.0, 1 / e)])
def test_rejects_the_singular_area_boundary(
    wall: ExponentialWaveSpeedWallLaw,
    operation: str,
    alpha: float,
    boundary: float,
) -> None:
    law = replace(wall, reference_area=1, alpha=alpha)
    evaluate = getattr(law, operation)
    assert isfinite(evaluate(sqrt(boundary)))
    with pytest.raises(ValueError, match='kappa'):
        evaluate(boundary)
    with pytest.raises(ValueError, match='kappa'):
        evaluate(boundary**2)


@pytest.mark.parametrize('pressure', [inf, nan, 1e9, -1e9])
def test_rejects_unrepresentable_inverse(
    wall: ExponentialWaveSpeedWallLaw, pressure: float
) -> None:
    with pytest.raises(ValueError, match='pressure'):
        wall.area(pressure)


@pytest.mark.parametrize(
    ('parameter', 'value'),
    [
        ('reference_area', 0),
        ('reference_wave_speed', -1),
        ('density', inf),
        ('reference_pressure', nan),
        ('alpha', inf),
        ('reference_wave_speed', 1e200),
    ],
)
def test_rejects_invalid_parameters(
    wall: ExponentialWaveSpeedWallLaw, parameter: str, value: float
) -> None:
    with pytest.raises(ValueError, match=parameter):
        replace(wall, **{parameter: value})


def test_velocity_comes_from_signed_volumetric_flow(wall: ExponentialWaveSpeedWallLaw) -> None:
    state = VesselState(area=wall.reference_area, flow=-0.25 * wall.reference_area)
    assert state.velocity == pytest.approx(-0.25)


@pytest.mark.parametrize(('area', 'flow', 'message'), [(0.0, 0.0, 'area'), (1.0, inf, 'flow')])
def test_rejects_invalid_state(area: float, flow: float, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        VesselState(area=area, flow=flow)

from dataclasses import replace
from math import exp, inf, nan
from typing import cast

import pytest

from bohaemia.vessel import (
    CharacteristicPair,
    ElasticCharacteristics,
    ExponentialWaveSpeedWallLaw,
    VesselEnd,
    VesselState,
)


@pytest.mark.parametrize('alpha', [-0.4, 0.0, 0.5, 1.4])
@pytest.mark.parametrize('ratio', [0.8, 1.2])
def test_characteristic_integral_derivative(
    wall: ExponentialWaveSpeedWallLaw, alpha: float, ratio: float
) -> None:
    law = replace(wall, alpha=alpha)
    area = ratio * law.reference_area
    step = law.reference_area * 1e-5
    derivative = (
        law.characteristic_integral(area + step) - law.characteristic_integral(area - step)
    ) / (2 * step)

    assert law.characteristic_integral(law.reference_area) == 0
    assert derivative == pytest.approx(law.wave_speed(area) / area, rel=1e-8)


@pytest.mark.parametrize('alpha', [-0.4, 0.0, 1e-14, 0.5, 1.4])
@pytest.mark.parametrize(('ratio', 'velocity'), [(0.45, -0.6), (1.0, 0.25), (1.6, 0.8)])
def test_invariants_round_trip_at_nonzero_reference_velocity(
    wall: ExponentialWaveSpeedWallLaw, alpha: float, ratio: float, velocity: float
) -> None:
    law = replace(wall, alpha=alpha)
    characteristics = ElasticCharacteristics(law, reference_velocity=0.25)
    area = ratio * law.reference_area
    state = VesselState(area=area, flow=area * velocity)
    recovered = characteristics.state_from_invariants(characteristics.invariants(state))

    assert recovered.area == pytest.approx(state.area, rel=1e-14, abs=0)
    assert recovered.flow == pytest.approx(state.flow, rel=1e-14, abs=0)


def test_speeds_and_invariants_at_the_reference_state(wall: ExponentialWaveSpeedWallLaw) -> None:
    reference_velocity = -0.5
    characteristics = ElasticCharacteristics(wall, reference_velocity=reference_velocity)
    state = VesselState(area=wall.reference_area, flow=wall.reference_area * reference_velocity)

    assert characteristics.invariants(state) == CharacteristicPair(0, 0)
    assert characteristics.speeds(state) == CharacteristicPair(-0.5 + 6, -0.5 - 6)


@pytest.mark.parametrize(
    ('invariants', 'direction'),
    [(CharacteristicPair(1e-5, 0), 1), (CharacteristicPair(0, -1e-5), -1)],
)
def test_small_wave_preserves_the_opposite_invariant_and_recovers_the_water_hammer_sign(
    wall: ExponentialWaveSpeedWallLaw, invariants: CharacteristicPair, direction: int
) -> None:
    characteristics = ElasticCharacteristics(wall, reference_velocity=0.25)
    state = characteristics.state_from_invariants(invariants)
    delta_pressure = wall.pressure(state.area) - wall.reference_pressure
    delta_velocity = state.velocity - characteristics.reference_velocity

    assert characteristics.invariants(state) == pytest.approx(invariants, abs=1e-14)
    assert delta_pressure > 0
    assert delta_pressure / (wall.density * wall.reference_wave_speed * delta_velocity) == (
        pytest.approx(direction, rel=1e-6)
    )


def test_interior_characteristic_at_each_subcritical_end(wall: ExponentialWaveSpeedWallLaw) -> None:
    characteristics = ElasticCharacteristics(wall)
    area = 1.2 * wall.reference_area
    state = VesselState(area=area, flow=-0.8 * area)
    plus, minus = characteristics.invariants(state)

    assert plus != minus
    assert characteristics.interior_invariant(state, end=VesselEnd.INLET) == minus
    assert characteristics.interior_invariant(state, end=VesselEnd.OUTLET) == plus


def test_interior_selection_requires_a_vessel_end(wall: ExponentialWaveSpeedWallLaw) -> None:
    state = VesselState(wall.reference_area, 0)
    with pytest.raises(TypeError, match='end must be a VesselEnd'):
        ElasticCharacteristics(wall).interior_invariant(state, end=cast('VesselEnd', 'inlet'))


@pytest.mark.parametrize('speed_ratio', [-2, -1, 1, 2])
def test_rejects_interior_selection_outside_subcritical_flow(
    wall: ExponentialWaveSpeedWallLaw, speed_ratio: float
) -> None:
    law = replace(wall, reference_area=1)
    state = VesselState(area=law.reference_area, flow=speed_ratio * law.reference_wave_speed)
    with pytest.raises(ValueError, match='subcritical'):
        ElasticCharacteristics(law).interior_invariant(state, end=VesselEnd.INLET)


@pytest.mark.parametrize('alpha', [-1.0, 1.0])
def test_characteristic_inverse_rejects_the_singular_branch(
    wall: ExponentialWaveSpeedWallLaw, alpha: float
) -> None:
    law = replace(wall, alpha=alpha)
    boundary = 2 * law.reference_wave_speed / alpha
    near_boundary = wall.reference_area * exp((1 - 1e-6) / alpha)
    integral = law.characteristic_integral(near_boundary)

    assert law.area_from_characteristic_integral(integral) == pytest.approx(
        near_boundary,
        rel=1e-14,
        abs=0,
    )
    with pytest.raises(ValueError, match='admissible wall domain'):
        law.area_from_characteristic_integral(boundary)
    with pytest.raises(ValueError, match='admissible wall domain'):
        law.area_from_characteristic_integral(1.1 * boundary)


@pytest.mark.parametrize('integral', [inf, nan])
def test_rejects_nonfinite_characteristic_integral(
    wall: ExponentialWaveSpeedWallLaw, integral: float
) -> None:
    with pytest.raises(ValueError, match='admissible wall domain'):
        wall.area_from_characteristic_integral(integral)


@pytest.mark.parametrize('integral', [-1e6, 1e6])
def test_rejects_unrepresentable_area_from_characteristic_integral(
    wall: ExponentialWaveSpeedWallLaw, integral: float
) -> None:
    with pytest.raises(ValueError, match='representable area range'):
        replace(wall, alpha=0).area_from_characteristic_integral(integral)

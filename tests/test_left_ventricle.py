from dataclasses import replace
from math import exp, inf, nan

import pytest

from bohaemia.heart import DoubleHillActivation, LeftVentricle

PA_PER_MMHG = 133.322
M3_PER_ML = 1e-6
PERIOD = 60 / 70


@pytest.fixture
def chamber() -> LeftVentricle:
    return LeftVentricle(
        activation=DoubleHillActivation(
            period=PERIOD,
            rise_time=0.303 * PERIOD,
            decay_time=0.508 * PERIOD,
            rise_exponent=1.32,
            decay_exponent=21.9,
        ),
        end_systolic_elastance=3 * PA_PER_MMHG / M3_PER_ML,
        dead_volume=-2 * M3_PER_ML,
        passive_pressure_scale=2.3 * PA_PER_MMHG,
        passive_stiffness=0.013 / M3_PER_ML,
    )


@pytest.mark.parametrize('volume_ml', [97.0, 120.0])
def test_diastolic_and_peak_systolic_limits(chamber: LeftVentricle, volume_ml: float) -> None:
    volume = volume_ml * M3_PER_ML
    passive_mmhg = 2.3 * exp(0.013 * volume_ml)
    active_mmhg = 3 * (volume_ml + 2)
    slope_conversion = PA_PER_MMHG / M3_PER_ML
    assert chamber.activation(0) == 0
    assert chamber.activation(chamber.activation.peak_time) == 1
    assert chamber.pressure(0, volume) == pytest.approx(passive_mmhg * PA_PER_MMHG)
    assert chamber.pressure(chamber.activation.peak_time, volume) == pytest.approx(
        active_mmhg * PA_PER_MMHG
    )
    assert chamber.pressure_slope(0, volume) == pytest.approx(
        slope_conversion * 0.013 * passive_mmhg
    )
    assert chamber.pressure_slope(chamber.activation.peak_time, volume) == pytest.approx(
        slope_conversion * 3
    )


def test_periodic_activation_and_fixed_volume_cycle(chamber: LeftVentricle) -> None:
    beat = chamber.activation
    volume = 97 * M3_PER_ML
    elapsed = PERIOD / 4
    passive = chamber.pressure(0, volume)
    peak = chamber.pressure(beat.peak_time, volume)

    assert beat.peak_time == pytest.approx(0.36719, abs=5e-6)
    assert beat(elapsed) == pytest.approx(0.730556, abs=1e-6)
    assert beat(elapsed + PERIOD) == pytest.approx(beat(elapsed), abs=1e-14)
    assert beat(elapsed - PERIOD) == pytest.approx(beat(elapsed), abs=1e-14)
    assert beat(PERIOD - 1e-9) == pytest.approx(0, abs=1e-10)
    assert beat(PERIOD + 1e-9) == pytest.approx(0, abs=1e-10)

    for fraction in (0, 0.25, 0.5, 0.75, 1):
        time = fraction * PERIOD
        pressure = chamber.pressure(time, volume)
        assert passive <= pressure <= peak
        assert chamber.pressure(time + PERIOD, volume) == pytest.approx(pressure)

    step = 1e-10
    difference = chamber.pressure(elapsed, volume + step) - chamber.pressure(elapsed, volume - step)
    assert chamber.pressure_slope(elapsed, volume) == pytest.approx(difference / (2 * step))


def test_relaxation_timing_varies_independently_of_passive_stiffness(
    chamber: LeftVentricle,
) -> None:
    delayed = replace(chamber, activation=replace(chamber.activation, decay_time=0.55 * PERIOD))
    volume = 97 * M3_PER_ML
    relaxation = 0.55 * PERIOD
    assert delayed.pressure(relaxation, volume) > chamber.pressure(relaxation, volume)
    assert delayed.pressure(0, volume) == chamber.pressure(0, volume)
    assert delayed.pressure_slope(0, volume) == chamber.pressure_slope(0, volume)


@pytest.mark.parametrize('volume', [-1e-6, inf, nan])
def test_rejects_invalid_chamber_volume(chamber: LeftVentricle, volume: float) -> None:
    with pytest.raises(ValueError, match='volume'):
        chamber.pressure(0, volume)


def test_rejects_invalid_activation_and_material_parameters(chamber: LeftVentricle) -> None:
    with pytest.raises(ValueError, match='decay_time'):
        replace(chamber.activation, decay_time=0)
    with pytest.raises(ValueError, match='passive_stiffness'):
        replace(chamber, passive_stiffness=-1)
    with pytest.raises(ValueError, match='time'):
        chamber.activation(inf)
    with pytest.raises(ValueError, match='passive pressure'):
        chamber.pressure(0, 1)

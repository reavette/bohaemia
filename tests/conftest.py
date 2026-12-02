from math import pi

import pytest

from bohaemia.heart import DoubleHillActivation, LeftVentricle
from bohaemia.vessel import ExponentialWaveSpeedWallLaw


@pytest.fixture
def wall() -> ExponentialWaveSpeedWallLaw:
    """Return the elastic wall of the uniform tube in the pulse chapter."""
    return ExponentialWaveSpeedWallLaw(
        reference_area=pi * 0.01**2,
        reference_pressure=10_000,
        reference_wave_speed=6,
        density=1060,
    )


@pytest.fixture
def chamber() -> LeftVentricle:
    """Return the ventricular chamber from the fixed-volume verification."""
    period = 60 / 70
    pa_per_mmhg = 133.322
    m3_per_ml = 1e-6
    return LeftVentricle(
        activation=DoubleHillActivation(
            period=period,
            rise_time=0.303 * period,
            decay_time=0.508 * period,
            rise_exponent=1.32,
            decay_exponent=21.9,
        ),
        end_systolic_elastance=3 * pa_per_mmhg / m3_per_ml,
        dead_volume=-2 * m3_per_ml,
        passive_pressure_scale=2.3 * pa_per_mmhg,
        passive_stiffness=0.013 / m3_per_ml,
    )

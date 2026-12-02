from math import pi

import pytest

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

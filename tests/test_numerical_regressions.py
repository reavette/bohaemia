from math import nextafter, pi

import pytest

from bohaemia.boundary_conditions._subcritical import pressure_flow_state
from bohaemia.boundary_conditions.junctions import JunctionEndpoint, lossless_junction_states
from bohaemia.case._load import _signal
from bohaemia.case._schema import PeriodicSignal
from bohaemia.discretisation import ElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._runge_kutta import TimeKnots
from bohaemia.vessel import ExponentialWaveSpeedWallLaw, VesselEnd, VesselState
from bohaemia.vessel.womersley import WomersleyMode


def test_fast_pressure_boundary_rejects_later_subcritical_region() -> None:
    wall = ExponentialWaveSpeedWallLaw(1, 0, 1, 1, 0.25, 0)
    area = wall.area_from_characteristic_integral(7.6)
    with pytest.raises(ValueError, match='connected subcritical branch'):
        pressure_flow_state(wall, VesselState(1, 0), VesselEnd.INLET, wall.pressure(area), 0)


def test_static_junction_rejects_branch_past_sonic_point() -> None:
    wall = ExponentialWaveSpeedWallLaw(1, 0, 1, 1, 0.25, 0)
    operator = ElasticFiniteVolume(UniformGrid(1, 3), wall)
    shift = 7.6
    area = wall.area_from_characteristic_integral(shift)
    endpoints = {
        'inlet': JunctionEndpoint(VesselEnd.INLET, operator, VesselState(area, -shift * area)),
        'outlet': JunctionEndpoint(VesselEnd.OUTLET, operator, VesselState(1, 0)),
    }
    with pytest.raises(ValueError, match='subcritical'):
        lossless_junction_states(endpoints, static_pressure=True)


@pytest.mark.parametrize('cycle', [-5, -1, 0, 1, 5, 11])
def test_period_boundary_has_distinct_left_and_right_signal_values(cycle: int) -> None:
    period = 0.8
    waveform = _signal(PeriodicSignal(period_s=period, knots=[[0.0, 0.0], [period, 1.0]]))
    knot = cycle * period
    left = nextafter(knot, float('-inf'))
    assert TimeKnots((0,), period).next_after(left) == knot
    assert waveform(left) == pytest.approx(1.0)
    assert waveform(knot) == 0


def test_womersley_converges_to_parabolic_flow_at_small_frequency() -> None:
    radius = 0.001
    viscosity = 0.004
    mode = WomersleyMode(radius, 1050, viscosity, 1e-20)
    area = pi * radius**2
    assert mode.velocity(1, radius_fraction=0.5) == pytest.approx(1.5 / area)
    assert mode.wall_shear(1) == pytest.approx(-4 * viscosity / (radius * area))

from dataclasses import replace
from math import exp, inf, pi

import pytest

from bohaemia.boundary_conditions import (
    NetworkInlet,
    TerminalImpedance,
)
from bohaemia.discretisation import (
    BoundaryFluxes,
    ConservedPair,
    ElasticFiniteVolume,
    ElasticVesselSolver,
    TaperedElasticFiniteVolume,
    UniformGrid,
    VesselSnapshot,
)
from bohaemia.network import (
    ElasticNetworkSolver,
    NetworkVessel,
)
from bohaemia.vessel import (
    ExponentialWaveSpeedWallLaw,
    FluidFriction,
    VesselState,
)


@pytest.mark.parametrize(('exponent', 'coefficient'), [(2, 8 * pi), (9, 22 * pi)])
@pytest.mark.parametrize('velocity', [-0.2, 0, 0.2])
def test_momentum_source(exponent: float, coefficient: float, velocity: float) -> None:
    viscosity = 0.004
    area = 3e-4
    density = 1060
    state = VesselState(area, area * velocity)
    friction = FluidFriction(viscosity, exponent)
    expected_source = -coefficient * viscosity * velocity / density

    assert friction.momentum_source(state, density=density) == pytest.approx(expected_source)
    if velocity:
        assert friction.momentum_source(state, density=density) * velocity < 0
    else:
        assert friction.momentum_source(state, density=density) == 0


@pytest.mark.parametrize('velocity', [-0.2, 0.2])
def test_isolated_velocity_decay_in_both_solvers(
    wall: ExponentialWaveSpeedWallLaw, velocity: float
) -> None:
    viscosity = 0.004
    friction = FluidFriction(viscosity)
    operator = ElasticFiniteVolume(UniformGrid(0.24, 6), wall)
    area = wall.reference_area
    initial = (VesselState(area, area * velocity),) * operator.grid.cell_count
    decay_rate = 22 * pi * viscosity / (wall.density * area)
    end_time = 0.6

    def equal_fluxes(snapshot: VesselSnapshot) -> BoundaryFluxes:
        flux = operator.physical_flux(snapshot.states[0])
        return BoundaryFluxes(flux, flux)

    def inlet(time: float) -> float:
        return area * velocity * exp(-decay_rate * time)

    vessel = ElasticVesselSolver(operator, friction=friction, accuracy_order=1)
    network = ElasticNetworkSolver(
        {'tube': NetworkVessel(operator, 'in', 'out', friction=friction)},
        {'in': NetworkInlet(inlet), 'out': TerminalImpedance(0, wall.reference_pressure)},
        accuracy_order=1,
    )
    single = vessel.solve(initial, end_time=end_time, boundary_fluxes=equal_fluxes)
    coupled = network.solve({'tube': initial}, end_time=end_time)

    for vessel_snapshot, network_snapshot in zip(single, coupled, strict=True):
        assert vessel_snapshot.time == pytest.approx(network_snapshot.time, rel=0, abs=1e-14)
        for states in (vessel_snapshot.states, network_snapshot.states['tube']):
            expected_velocity = velocity * exp(-decay_rate * vessel_snapshot.time)
            for state in states:
                assert state.area == pytest.approx(area, rel=0, abs=1e-17)
                assert state.velocity == pytest.approx(expected_velocity, rel=0, abs=1e-14)


def test_friction_uses_updated_area_in_each_tapered_cell(wall: ExponentialWaveSpeedWallLaw) -> None:
    grid = UniformGrid(0.2, 3)
    operator = TaperedElasticFiniteVolume(
        grid, lambda x: replace(wall, reference_area=wall.reference_area * (1 - x))
    )
    initial = tuple(VesselState(law.reference_area, 1e-4) for law in operator.cell_walls)
    friction = FluidFriction(0.004)
    end_time = 0.002

    def fluxes(_: VesselSnapshot) -> BoundaryFluxes:
        return BoundaryFluxes(ConservedPair(1.5e-4, 0), ConservedPair(0.5e-4, 0))

    inviscid = list(
        ElasticVesselSolver(operator, accuracy_order=1).solve(
            initial, end_time=end_time, boundary_fluxes=fluxes
        )
    )
    viscous = list(
        ElasticVesselSolver(operator, friction=friction, accuracy_order=1).solve(
            initial, end_time=end_time, boundary_fluxes=fluxes
        )
    )
    assert [step.time for step in viscous] == [0, end_time]
    transported = inviscid[-1].states
    assert transported[0].area != initial[0].area
    for undamped, damped in zip(transported, viscous[-1].states, strict=True):
        assert damped.area == undamped.area
        rate = 22 * pi * friction.dynamic_viscosity / (wall.density * undamped.area)
        assert damped.flow == pytest.approx(undamped.flow * exp(-rate * end_time), rel=0, abs=1e-19)


def test_zero_viscosity_and_strong_damping() -> None:
    state = VesselState(1e-8, -1e-9)
    zero_viscosity = FluidFriction(0)
    density = 1000
    timestep = 0.01
    friction = FluidFriction(0.004, profile_exponent=2)
    assert zero_viscosity.momentum_source(state, density=density) == 0
    assert zero_viscosity.advance(state, density=density, timestep=timestep) == state
    damped = friction.advance(state, density=density, timestep=timestep)
    assert state.flow < damped.flow < 0
    assert damped.area == state.area
    expected = state.flow * exp(-8 * pi * 0.004 * timestep / (density * state.area))
    assert damped.flow == pytest.approx(expected, rel=1e-13, abs=0)


@pytest.mark.parametrize(
    ('viscosity', 'exponent', 'diagnostic'),
    [(-0.004, 9, 'non-negative'), (inf, 9, 'finite'), (0.004, 0, 'positive')],
)
def test_rejects_invalid_closure(viscosity: float, exponent: float, diagnostic: str) -> None:
    with pytest.raises(ValueError, match=diagnostic):
        FluidFriction(viscosity, exponent)

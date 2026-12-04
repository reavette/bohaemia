from cmath import phase
from dataclasses import replace
from itertools import pairwise
from math import cos, exp, fsum, inf, nan, pi, sin, sqrt

import pytest

from bohaemia.boundary_conditions import (
    NetworkInlet,
    NetworkJunction,
    TerminalImpedance,
    WindkesselOutlet,
    lossless_junction_fluxes,
)
from bohaemia.discretisation import (
    BoundaryFluxes,
    ElasticFiniteVolume,
    ElasticVesselSolver,
    TaperedElasticFiniteVolume,
    UniformGrid,
    VesselSnapshot,
)
from bohaemia.network import ElasticNetworkSolver, NetworkVessel
from bohaemia.vessel import ExponentialWaveSpeedWallLaw, VesselState


@pytest.mark.parametrize('gamma', [-1, inf, nan])
def test_rejects_invalid_wall_viscosity(wall: ExponentialWaveSpeedWallLaw, gamma: float) -> None:
    with pytest.raises(ValueError, match='gamma'):
        replace(wall, gamma=gamma)


@pytest.mark.parametrize('area_rate', [-1e-4, 0, 1e-4])
def test_kelvin_voigt_pressure(wall: ExponentialWaveSpeedWallLaw, area_rate: float) -> None:
    gamma = 40.0
    law = replace(wall, gamma=gamma)
    area = 1.12 * wall.reference_area
    assert law.viscous_pressure(area, area_rate=area_rate) == pytest.approx(
        gamma * area_rate / sqrt(area)
    )
    assert law.pressure(area) == wall.pressure(area)


def _standing_mode(wall: ExponentialWaveSpeedWallLaw, cell_count: int, end_time: float) -> complex:
    grid = UniformGrid(0.3, cell_count)
    operator = ElasticFiniteVolume(grid, wall)
    area = wall.reference_area
    wavenumber = pi / grid.length
    amplitude = 1e-5 * area * wall.reference_wave_speed
    modes = [(sin(wavenumber * x), cos(wavenumber * x)) for x in grid.cell_centres]
    initial = tuple(VesselState(area, amplitude * flow_mode) for _, flow_mode in modes)

    def reflect(snapshot: VesselSnapshot) -> BoundaryFluxes:
        # Zero pressure perturbation at the ends, with symmetric flow.
        left, right = snapshot.states[0], snapshot.states[-1]
        return BoundaryFluxes(
            operator.interface_flux(VesselState(2 * area - left.area, left.flow), left),
            operator.interface_flux(right, VesselState(2 * area - right.area, right.flow)),
        )

    solver = ElasticVesselSolver(operator, accuracy_order=1)
    states = initial
    for snapshot in solver.solve(initial, end_time=end_time, boundary_fluxes=reflect):
        states = snapshot.states

    diffusivity = wall.gamma * sqrt(area) / wall.density
    decay = diffusivity * wavenumber**2 / 2
    omega = sqrt((wall.reference_wave_speed * wavenumber) ** 2 - decay**2)
    area_mode = (
        2
        / cell_count
        * fsum(
            (state.area - area) * area_mode
            for state, (area_mode, _) in zip(states, modes, strict=True)
        )
    )
    flow_mode = (
        2
        / cell_count
        * fsum(state.flow * flow_mode for state, (_, flow_mode) in zip(states, modes, strict=True))
    )
    return (flow_mode + complex(decay, omega) * area_mode / wavenumber) / amplitude


@pytest.mark.parametrize('alpha', [0.5, 1.5])
def test_harmonic_attenuation_and_phase_refine(
    wall: ExponentialWaveSpeedWallLaw, alpha: float
) -> None:
    elastic = replace(wall, alpha=alpha, gamma=0)
    viscous = replace(elastic, gamma=20_000)
    end_time = 0.09
    wavenumber = pi / 0.3
    omega_elastic = wall.reference_wave_speed * wavenumber
    diffusivity = viscous.gamma * sqrt(wall.reference_area) / wall.density
    decay = diffusivity * wavenumber**2 / 2
    expected_amplitude = exp(-decay * end_time)
    expected_phase = (sqrt(omega_elastic**2 - decay**2) - omega_elastic) * end_time

    errors = []
    for cells in (32, 64, 128):
        control = _standing_mode(elastic, cells, end_time)
        damped = _standing_mode(viscous, cells, end_time)
        assert abs(damped) < abs(control) < 1
        corrected = damped / control
        errors.append(
            (abs(abs(corrected) - expected_amplitude), abs(phase(corrected) - expected_phase))
        )

    for coarse, fine in pairwise(errors):
        assert all(after < before for before, after in zip(coarse, fine, strict=True)), errors
    assert errors[-1] == pytest.approx((0, 0), abs=0.02)
    assert _standing_mode(replace(elastic, gamma=0), 32, end_time) == _standing_mode(
        replace(wall, alpha=alpha), 32, end_time
    )


def test_viscous_network_preserves_rest(wall: ExponentialWaveSpeedWallLaw) -> None:
    grid = UniformGrid(0.15, 5)
    left = ElasticFiniteVolume(grid, replace(wall, gamma=80))
    right = TaperedElasticFiniteVolume(
        grid,
        lambda x: replace(wall, gamma=80 + x * 100, reference_area=(1 - x) * wall.reference_area),
    )
    initial = {
        'left': (VesselState(wall.reference_area, 0),) * grid.cell_count,
        'right': tuple(VesselState(law.reference_area, 0) for law in right.cell_walls),
    }
    network = ElasticNetworkSolver(
        vessels={
            'left': NetworkVessel(left, 'source', 'join'),
            'right': NetworkVessel(right, 'join', 'load'),
        },
        nodes={
            'source': NetworkInlet(lambda _: 0),
            'join': NetworkJunction(lossless_junction_fluxes),
            'load': WindkesselOutlet(2e7, 6e7, 2e-9, wall.reference_pressure),
        },
        accuracy_order=1,
    )
    for snapshot in network.solve(initial, end_time=0.03):
        assert snapshot.states == initial
        assert snapshot.capacitor_pressures['load'] == wall.reference_pressure


def test_implicit_diffusion_smooths_flow_and_stays_bounded(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    law = replace(wall, gamma=1e8)
    operator = ElasticFiniteVolume(UniformGrid(0.3, 3), law)
    elastic = ElasticFiniteVolume(operator.grid, wall)
    initial = tuple(VesselState(wall.reference_area, flow) for flow in (1e-5, 3e-5, 2e-5))
    terminal = TerminalImpedance(0, wall.reference_pressure)
    end_time = 0.004

    def fluxes(snapshot: VesselSnapshot) -> BoundaryFluxes:
        return BoundaryFluxes(
            elastic.physical_flux(snapshot.states[0]),
            elastic.physical_flux(terminal.state(wall, snapshot.states[-1])),
        )

    updated = []
    for current in (elastic, operator):
        trajectory = list(
            ElasticVesselSolver(current, accuracy_order=1).solve(
                initial, end_time=end_time, boundary_fluxes=fluxes
            )
        )
        assert [snapshot.time for snapshot in trajectory] == [0, end_time]
        updated.append(trajectory[-1].states)
    transported, damped = updated
    assert tuple(state.area for state in damped) == tuple(state.area for state in transported)
    assert (
        min(state.flow for state in transported)
        < damped[0].flow
        < max(state.flow for state in transported)
    )
    assert damped[0].flow == pytest.approx(damped[-1].flow, rel=1e-3)
    assert fsum(state.velocity for state in damped) == pytest.approx(
        fsum(state.velocity for state in transported), rel=1e-12
    )

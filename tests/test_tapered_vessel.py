from dataclasses import replace
from math import fsum, isclose

import pytest

from bohaemia.boundary_conditions import (
    CharacteristicBoundaries,
    NetworkInlet,
    NetworkJunction,
    TerminalImpedance,
    WindkesselOutlet,
    lossless_junction_fluxes,
)
from bohaemia.discretisation import (
    ElasticFiniteVolume,
    ElasticVesselSolver,
    TaperedElasticFiniteVolume,
    UniformGrid,
)
from bohaemia.network import (
    ElasticNetworkSolver,
    NetworkVessel,
)
from bohaemia.vessel import (
    ExponentialWaveSpeedWallLaw,
    VesselEnd,
    VesselState,
    WallLaw,
)


def _wall_at(wall: ExponentialWaveSpeedWallLaw, fraction: float) -> ExponentialWaveSpeedWallLaw:
    return replace(
        wall,
        reference_area=wall.reference_area * (1 - 0.45 * fraction),
        reference_wave_speed=wall.reference_wave_speed * (1 + 0.4 * fraction),
        alpha=wall.alpha * (1 + 0.25 * fraction),
        reference_pressure=wall.reference_pressure + 300 * fraction,
    )


def test_constant_wall_reproduces_uniform_trajectory(wall: ExponentialWaveSpeedWallLaw) -> None:
    grid = UniformGrid(0.24, 8)
    states = tuple(
        VesselState(wall.reference_area * (1 + 0.05 * x / grid.length), 3e-5)
        for x in grid.cell_centres
    )
    inlet = NetworkInlet(lambda time: 3e-5 * (1 + time))
    outlet = TerminalImpedance.matched(wall)
    uniform = ElasticFiniteVolume(grid, wall)
    tapered = TaperedElasticFiniteVolume(grid, lambda _: wall)
    end_time = 0.03

    expected = list(
        ElasticVesselSolver(uniform, accuracy_order=1).solve(
            states,
            end_time=end_time,
            boundary_fluxes=CharacteristicBoundaries(uniform, inlet.flow, outlet),
        )
    )
    actual = list(
        ElasticVesselSolver(tapered, accuracy_order=1).solve(
            states,
            end_time=end_time,
            boundary_fluxes=CharacteristicBoundaries(tapered, inlet.flow, outlet),
        )
    )

    assert actual == expected


def test_constant_pressure_equilibrium_with_junction_and_windkessel(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    left_grid = UniformGrid(0.17, 11)
    right_grid = UniformGrid(0.13, 7)
    left = TaperedElasticFiniteVolume(left_grid, lambda x: _wall_at(wall, x / 0.3))
    right = TaperedElasticFiniteVolume(
        right_grid, lambda x: _wall_at(wall, (left_grid.length + x) / 0.3)
    )
    pressure = wall.reference_pressure + 2700
    initial = {
        name: tuple(VesselState(law.area(pressure), 0) for law in operator.cell_walls)
        for name, operator in (('left', left), ('right', right))
    }
    solver = ElasticNetworkSolver(
        vessels={
            'left': NetworkVessel(left, 'inlet', 'join'),
            'right': NetworkVessel(right, 'join', 'outlet'),
        },
        nodes={
            'inlet': NetworkInlet(lambda _: 0),
            'join': NetworkJunction(lossless_junction_fluxes),
            'outlet': WindkesselOutlet(2e7, 7e7, 2e-9, pressure),
        },
        accuracy_order=1,
    )
    end_time = 0.16
    for snapshot in solver.solve(initial, end_time=end_time):
        assert isclose(snapshot.capacitor_pressures['outlet'], pressure, rel_tol=0, abs_tol=1e-9)
        for name, states in snapshot.states.items():
            for state, target in zip(states, initial[name], strict=True):
                assert isclose(state.area, target.area, rel_tol=0, abs_tol=2e-17)
                assert state.flow == pytest.approx(0, rel=0, abs=2e-16)
    assert snapshot.time == end_time


def _steady_area(wall: WallLaw, flow: float, total_pressure: float) -> float:
    # For constant Q, solve the steady Bernoulli relation on its subcritical branch.
    area = wall.area(total_pressure)
    for _ in range(16):
        area = wall.area(total_pressure - wall.density / 2 * (flow / area) ** 2)
    assert wall.pressure(area) + wall.density / 2 * (flow / area) ** 2 == pytest.approx(
        total_pressure, rel=0, abs=1e-9
    )
    return area


def test_convergence_to_steady_tapered_flow(wall: ExponentialWaveSpeedWallLaw) -> None:
    length = 0.3
    flow = 2e-4
    total_pressure = 12_500
    errors = []
    for count in (12, 24, 48):
        grid = UniformGrid(length, count)
        operator = TaperedElasticFiniteVolume(grid, lambda x: _wall_at(wall, x / length))
        initial = tuple(
            VesselState(_steady_area(cell_wall, flow, total_pressure), flow)
            for cell_wall in operator.cell_walls
        )
        local_operator, _ = operator.endpoint(VesselEnd.OUTLET, initial[-1])
        outlet_wall = local_operator.wall
        outlet_area = _steady_area(outlet_wall, flow, total_pressure)
        outlet = TerminalImpedance(
            impedance=TerminalImpedance.matched(outlet_wall).impedance,
            reference_pressure=outlet_wall.pressure(outlet_area),
            reference_flow=flow,
        )
        snapshots = list(
            ElasticVesselSolver(operator, accuracy_order=1).solve(
                initial,
                end_time=0.04,
                boundary_fluxes=CharacteristicBoundaries(operator, lambda _: flow, outlet),
            )
        )
        errors.append(
            fsum(
                abs(state.area - target.area) / wall.reference_area + abs(state.flow - flow) / flow
                for state, target in zip(snapshots[-1].states, initial, strict=True)
            )
            / count
        )
    minimum_refinement_ratio = 1.8
    assert minimum_refinement_ratio * errors[1] < errors[0], errors
    assert minimum_refinement_ratio * errors[2] < errors[1], errors


def test_rejects_variable_fluid_density(wall: ExponentialWaveSpeedWallLaw) -> None:
    with pytest.raises(ValueError, match='constant fluid density'):
        TaperedElasticFiniteVolume(UniformGrid(0.3, 2), lambda x: replace(wall, density=1060 + x))

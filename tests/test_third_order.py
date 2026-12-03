from collections import deque
from math import exp, fsum

import pytest

from bohaemia.boundary_conditions import NetworkInlet, TerminalImpedance, WindkesselOutlet
from bohaemia.discretisation import ElasticFiniteVolume, TaperedElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._quadratic import gauss_positions
from bohaemia.network import ElasticNetworkSolver, NetworkVessel
from bohaemia.vessel import SquareRootWallLaw, VesselState

MINIMUM_ERROR_REDUCTION = 6


def _travelling_wave(wall: SquareRootWallLaw, x: float, time: float) -> VesselState:
    def speed_change(position: float) -> float:
        return 0.02 * exp(-(((position - 0.32) / 0.07) ** 2))

    reference_speed = wall.reference_wave_speed
    # W- is zero, so u = 4(c - c0) and dx/dt along W+ is c0 + 5(c - c0).
    delta = 0.0
    for _ in range(10):
        delta = speed_change(x - time * (reference_speed + 5 * delta))
    area = wall.reference_area * (1 + delta / reference_speed) ** 4
    return VesselState(area, 4 * delta * area)


def _wave_error(cell_count: int) -> float:
    wall = SquareRootWallLaw(1e-4, 10_000, 4, 1040)
    grid = UniformGrid(1, cell_count)
    solver = ElasticNetworkSolver(
        {'tube': NetworkVessel(ElasticFiniteVolume(grid, wall), 'in', 'out')},
        {
            'in': NetworkInlet(lambda time: _travelling_wave(wall, 0, time).flow),
            'out': TerminalImpedance.matched(wall),
        },
        cfl=0.6,
        accuracy_order=3,
    )

    def averages(time: float) -> tuple[VesselState, ...]:
        states = []
        for centre in grid.cell_centres:
            left, right = (
                _travelling_wave(wall, x, time) for x in gauss_positions(centre, grid.cell_width)
            )
            states.append(VesselState((left.area + right.area) / 2, (left.flow + right.flow) / 2))
        return tuple(states)

    end = 0.08
    final = deque(solver.solve({'tube': averages(0)}, end_time=end), maxlen=1)[0]
    return (
        fsum(
            abs(numerical.flow - exact.flow)
            for numerical, exact in zip(final.states['tube'], averages(end), strict=True)
        )
        / cell_count
    )


def test_third_order_resolves_a_smooth_nonlinear_wave() -> None:
    assert _wave_error(60) / _wave_error(120) > MINIMUM_ERROR_REDUCTION


def test_windkessel_coupling_converges_at_third_order_in_time() -> None:
    wall = SquareRootWallLaw(1e-4, 10_000, 4, 1040)
    grid = UniformGrid(0.12, 9)
    initial = {'tube': (VesselState(wall.reference_area, 0),) * grid.cell_count}
    vessel = NetworkVessel(ElasticFiniteVolume(grid, wall), 'in', 'out')
    nodes = {
        'in': NetworkInlet(lambda _: 0),
        'out': WindkesselOutlet(1e7, 1e8, 1e-9, wall.reference_pressure),
    }

    def capacitor_pressure(cfl: float) -> float:
        solver = ElasticNetworkSolver({'tube': vessel}, nodes, cfl=cfl, accuracy_order=3)
        snapshots = solver.solve(initial, end_time=0.025, initial_capacitor_pressures={'out': 9900})
        return deque(snapshots, maxlen=1)[0].capacitor_pressures['out']

    reference = capacitor_pressure(0.005)
    coarse = abs(capacitor_pressure(0.15) - reference)
    fine = abs(capacitor_pressure(0.075) - reference)
    assert coarse > MINIMUM_ERROR_REDUCTION * fine


def test_third_order_preserves_rest_in_a_tapered_vessel_with_windkessel() -> None:
    pressure = 10_000
    grid = UniformGrid(0.12, 9)

    def wall_at(x: float) -> SquareRootWallLaw:
        return SquareRootWallLaw(1e-4 * (1 - 2 * x), pressure, 4 + x, 1040)

    solver = ElasticNetworkSolver(
        {'tube': NetworkVessel(TaperedElasticFiniteVolume(grid, wall_at), 'in', 'out')},
        {'in': NetworkInlet(lambda _: 0), 'out': WindkesselOutlet(1e7, 1e8, 1e-9, pressure)},
        accuracy_order=3,
    )
    initial = tuple(VesselState(wall_at(x).reference_area, 0) for x in grid.cell_centres)
    final = deque(solver.solve({'tube': initial}, end_time=0.025), maxlen=1)[0]
    assert final.capacitor_pressures['out'] == pytest.approx(pressure, rel=0, abs=1e-8)
    for start, end in zip(initial, final.states['tube'], strict=True):
        assert end.area == pytest.approx(start.area, rel=0, abs=1e-16)
        assert end.flow == pytest.approx(0, rel=0, abs=1e-15)

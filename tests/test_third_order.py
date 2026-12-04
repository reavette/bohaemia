from collections import deque
from itertools import pairwise
from math import cos, exp, fsum, pi, sin

import pytest

from bohaemia.boundary_conditions import NetworkInlet, TerminalImpedance, WindkesselOutlet
from bohaemia.case import NetworkCase, Probe
from bohaemia.case.results import record_case
from bohaemia.discretisation import ElasticFiniteVolume, TaperedElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._quadratic import (
    QuadraticFiniteVolume,
    constant_pressure_areas,
    gauss_positions,
)
from bohaemia.network import ElasticNetworkSolver, NetworkSnapshot, NetworkVessel
from bohaemia.vessel import ExponentialWaveSpeedWallLaw, SquareRootWallLaw, VesselState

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


@pytest.mark.parametrize('pressure', [10_000.0, 14_000.0])
@pytest.mark.parametrize('law', [SquareRootWallLaw, ExponentialWaveSpeedWallLaw])
def test_third_order_preserves_rest_in_a_tapered_vessel_with_windkessel(
    pressure: float, law: type[SquareRootWallLaw | ExponentialWaveSpeedWallLaw]
) -> None:
    grid = UniformGrid(0.2, 5)

    def wall_at(x: float) -> SquareRootWallLaw | ExponentialWaveSpeedWallLaw:
        return law(1e-4 * (1 - 1.75 * x), 10_000, 4 + 10 * x, 1040)

    operator = TaperedElasticFiniteVolume(grid, wall_at)
    solver = ElasticNetworkSolver(
        {'tube': NetworkVessel(operator, 'in', 'out')},
        {'in': NetworkInlet(lambda _: 0), 'out': WindkesselOutlet(1e7, 1e8, 1e-9, pressure)},
        accuracy_order=3,
    )
    initial = tuple(VesselState(area, 0) for area in constant_pressure_areas(operator, pressure))
    case = NetworkCase(
        solver,
        NetworkSnapshot(0, {'tube': initial}, {'out': pressure}),
        0.03,
        {'inlet': Probe('tube', 0), 'interior': Probe('tube', 0.093), 'outlet': Probe('tube', 0.2)},
    )
    final = deque(case.solve(), maxlen=1)[0]
    assert final.capacitor_pressures['out'] == pytest.approx(pressure, rel=0, abs=1e-8)
    for start, end in zip(initial, final.states['tube'], strict=True):
        assert end.area == pytest.approx(start.area, rel=0, abs=1e-16)
        assert end.flow == pytest.approx(0, rel=0, abs=1e-15)
    result = record_case(case, sample_intervals=4)
    for trace in result.probes.values():
        for sample in trace.samples:
            assert sample.pressure_pa == pytest.approx(pressure, rel=0, abs=1e-8)
            assert sample.flow_m3_per_s == pytest.approx(0, rel=0, abs=1e-15)


def test_tapered_reconstruction_resolves_a_smooth_area_perturbation() -> None:
    def wall_at(x: float) -> SquareRootWallLaw:
        return SquareRootWallLaw(1e-4 * (1 - 0.35 * x), 10_000, 4 + 2 * x, 1040)

    def area(x: float) -> float:
        return 1e-4 * (1 + 0.2 * cos(pi * x) + 0.1 * sin(2 * pi * x))

    def integral(x: float) -> float:
        return 1e-4 * (x + 0.2 * sin(pi * x) / pi - 0.1 * cos(2 * pi * x) / (2 * pi))

    def error(cell_count: int) -> float:
        grid = UniformGrid(1, cell_count)
        reconstruction = QuadraticFiniteVolume(TaperedElasticFiniteVolume(grid, wall_at))
        positions = grid.face_positions
        states = tuple(
            VesselState((integral(right) - integral(left)) / grid.cell_width, 0)
            for left, right in pairwise(positions)
        )
        return max(
            max(abs(cell.left.area - area(left)), abs(cell.right.area - area(right)))
            for cell, (left, right) in zip(
                reconstruction.reconstruct(states), pairwise(positions), strict=True
            )
        )

    assert error(20) / error(40) > MINIMUM_ERROR_REDUCTION

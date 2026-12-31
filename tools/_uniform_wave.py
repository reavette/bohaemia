# ruff: noqa: INP001
"""Analytical and numerical smooth-wave results for a uniform elastic tube."""

from collections import deque
from math import exp, fsum

from bohaemia.boundary_conditions import NetworkInlet, TerminalImpedance
from bohaemia.discretisation import ElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._quadratic import gauss_positions
from bohaemia.network import ElasticNetworkSolver, NetworkVessel
from bohaemia.vessel import SquareRootWallLaw, VesselState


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


def smooth_wave(cell_count: int) -> dict:
    """Compare the final numerical and analytical uniform-tube cell averages."""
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
    numerical = [state.flow for state in final.states['tube']]
    exact = [state.flow for state in averages(end)]
    return {
        'cells': cell_count,
        'length_m': grid.length,
        'start_s': 0.0,
        'end_s': end,
        'cfl': solver.cfl,
        'wall': {
            'area_m2': 1e-4,
            'pressure_pa': 10_000,
            'wave_speed_m_per_s': 4,
            'density_kg_per_m3': 1040,
        },
        'flow_m3_per_s': numerical,
        'analytical_flow_m3_per_s': exact,
        'mean_absolute_error_m3_per_s': fsum(
            abs(actual - expected) for actual, expected in zip(numerical, exact, strict=True)
        )
        / cell_count,
    }

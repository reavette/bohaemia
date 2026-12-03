from itertools import pairwise
from math import fsum, inf, nan, nextafter

import pytest

from bohaemia.discretisation import (
    BoundaryFluxes,
    ConservedPair,
    ElasticFiniteVolume,
    ElasticVesselSolver,
    UniformGrid,
    VesselSnapshot,
)
from bohaemia.vessel import (
    ExponentialWaveSpeedWallLaw,
    VesselState,
)


def test_rest_is_preserved_and_last_step_reaches_end_time(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 4), wall)
    solver = ElasticVesselSolver(operator, accuracy_order=1)
    rest = VesselState(area=1.1 * wall.reference_area, flow=0)
    initial = (rest,) * operator.grid.cell_count
    flux = operator.physical_flux(rest)
    end = 0.021
    snapshots = list(
        solver.solve(
            initial,
            end_time=end,
            boundary_fluxes=lambda _: BoundaryFluxes(flux, flux),
        )
    )

    assert snapshots[0] == VesselSnapshot(0, initial)
    assert snapshots[1].time < end
    assert snapshots[-1].time == end
    assert all(snapshot.states == initial for snapshot in snapshots)
    limit = solver.cfl * operator.grid.cell_width / operator.signal_speed(rest)
    steps = [right.time - left.time for left, right in pairwise(snapshots)]
    assert all(0 < step <= limit for step in steps)
    assert steps[0] == pytest.approx(limit)
    assert steps[-1] < limit


def test_evolving_solution_respects_cfl_and_conserves_volume(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    grid = UniformGrid(0.3, 4)
    operator = ElasticFiniteVolume(grid, wall)
    solver = ElasticVesselSolver(operator, cfl=0.9, accuracy_order=1)
    initial = tuple(
        VesselState(area=wall.reference_area * (0.98 + 0.01 * index), flow=2e-5 * index)
        for index in range(grid.cell_count)
    )
    evaluations: list[tuple[VesselSnapshot, BoundaryFluxes]] = []

    def boundary(snapshot: VesselSnapshot) -> BoundaryFluxes:
        inlet = ConservedPair(4e-5 + 1e-3 * snapshot.time, 0)
        outlet = operator.physical_flux(snapshot.states[-1])
        fluxes = BoundaryFluxes(inlet, outlet)
        evaluations.append((snapshot, fluxes))
        return fluxes

    end = 0.045
    snapshots = list(solver.solve(initial, end_time=end, boundary_fluxes=boundary))
    assert snapshots[-1].time == end
    assert snapshots[-1].states != initial
    assert [snapshot for snapshot, _ in evaluations] == snapshots[:-1]

    for (before, after), (_, fluxes) in zip(pairwise(snapshots), evaluations, strict=True):
        step = after.time - before.time
        limit = solver.cfl * grid.cell_width / max(map(operator.signal_speed, before.states))
        assert 0 < step <= limit
        volume_change = grid.cell_width * fsum(
            right.area - left.area for left, right in zip(before.states, after.states, strict=True)
        )
        assert volume_change == pytest.approx(
            step * (fluxes.inlet.area - fluxes.outlet.area), abs=1e-18
        )


def test_one_cell_forward_euler_update(wall: ExponentialWaveSpeedWallLaw) -> None:
    solver = ElasticVesselSolver(ElasticFiniteVolume(UniformGrid(0.3, 1), wall), accuracy_order=1)
    initial = VesselState(wall.reference_area, 2e-5)
    boundary = BoundaryFluxes(ConservedPair(1e-4, 5e-4), ConservedPair(4e-5, 1e-4))
    end = 0.004
    snapshots = list(solver.solve((initial,), end_time=end, boundary_fluxes=lambda _: boundary))

    first, last = snapshots
    assert first.states == (initial,)
    (final,) = last.states
    assert final.area == pytest.approx(initial.area + end / 0.3 * 6e-5)
    assert final.flow == pytest.approx(initial.flow + end / 0.3 * 4e-4)


@pytest.mark.parametrize('cfl', [0, -0.2, 1.01, inf, nan])
def test_rejects_invalid_cfl(wall: ExponentialWaveSpeedWallLaw, cfl: float) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 1), wall)
    with pytest.raises(ValueError, match='cfl'):
        ElasticVesselSolver(operator, cfl=cfl, accuracy_order=1)


def unexpected_boundary(_: VesselSnapshot) -> BoundaryFluxes:
    pytest.fail('Boundary fluxes must not be requested here')


def test_zero_duration_yields_only_the_start(wall: ExponentialWaveSpeedWallLaw) -> None:
    solver = ElasticVesselSolver(ElasticFiniteVolume(UniformGrid(0.3, 1), wall), accuracy_order=1)
    states = (VesselState(wall.reference_area, 0),)
    snapshots = list(
        solver.solve(states, start_time=2, end_time=2, boundary_fluxes=unexpected_boundary)
    )
    assert snapshots == [VesselSnapshot(2, states)]


@pytest.mark.parametrize(('start', 'end'), [(1, 0), (0, inf), (nan, 1)])
def test_rejects_invalid_time_interval(
    wall: ExponentialWaveSpeedWallLaw, start: float, end: float
) -> None:
    solver = ElasticVesselSolver(ElasticFiniteVolume(UniformGrid(0.3, 1), wall), accuracy_order=1)
    states = (VesselState(wall.reference_area, 0),)
    run = solver.solve(states, start_time=start, end_time=end, boundary_fluxes=unexpected_boundary)
    with pytest.raises(ValueError, match=r'(start|end)_time'):
        next(run)


def test_rejects_incorrect_initial_cell_count(wall: ExponentialWaveSpeedWallLaw) -> None:
    solver = ElasticVesselSolver(ElasticFiniteVolume(UniformGrid(0.3, 1), wall), accuracy_order=1)
    run = solver.solve((), end_time=1, boundary_fluxes=unexpected_boundary)
    with pytest.raises(ValueError, match='one entry per grid cell'):
        next(run)


def test_rejects_initial_state_outside_wall_domain(wall: ExponentialWaveSpeedWallLaw) -> None:
    solver = ElasticVesselSolver(ElasticFiniteVolume(UniformGrid(0.3, 1), wall), accuracy_order=1)
    states = (VesselState(10 * wall.reference_area, 0),)
    run = solver.solve(states, end_time=0, boundary_fluxes=unexpected_boundary)
    with pytest.raises(ValueError, match=r'cell 0 at t=0: .*kappa'):
        next(run)


def test_detects_timestep_that_cannot_advance_time(wall: ExponentialWaveSpeedWallLaw) -> None:
    solver = ElasticVesselSolver(ElasticFiniteVolume(UniformGrid(0.3, 1), wall), accuracy_order=1)
    states = (VesselState(wall.reference_area, 0),)
    start = 1e16
    run = solver.solve(
        states,
        start_time=start,
        end_time=nextafter(start, inf),
        boundary_fluxes=unexpected_boundary,
    )
    assert next(run) == VesselSnapshot(start, states)
    with pytest.raises(ValueError, match='CFL timestep cannot advance time'):
        next(run)


@pytest.mark.parametrize(
    ('fluxes', 'error'),
    [
        (
            BoundaryFluxes(ConservedPair(-1, 0), ConservedPair(0, 0)),
            'area must be finite and positive',
        ),
        (BoundaryFluxes(ConservedPair(0, 1e308), ConservedPair(0, -1e308)), 'flow must be finite'),
        (BoundaryFluxes(ConservedPair(1, 0), ConservedPair(0, 0)), 'kappa'),
    ],
)
def test_rejects_invalid_update_before_yielding_it(
    wall: ExponentialWaveSpeedWallLaw,
    fluxes: BoundaryFluxes,
    error: str,
) -> None:
    solver = ElasticVesselSolver(ElasticFiniteVolume(UniformGrid(0.3, 1), wall), accuracy_order=1)
    initial = [VesselState(wall.reference_area, 0)]
    run = solver.solve(initial, end_time=0.004, boundary_fluxes=lambda _: fluxes)
    first = next(run)

    with pytest.raises(ValueError, match=rf'cell 0 at t=0\.004: .*{error}'):
        next(run)
    assert tuple(initial) == first.states == (VesselState(wall.reference_area, 0),)

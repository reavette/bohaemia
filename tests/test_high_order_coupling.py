import json
from dataclasses import replace
from itertools import pairwise
from math import cos, exp, fsum, pi, sin
from pathlib import Path
from typing import TYPE_CHECKING

import pytest

from bohaemia.boundary_conditions import (
    CharacteristicBoundaries,
    NetworkInlet,
    TerminalImpedance,
    VentricularInlet,
    VentricularInletState,
)
from bohaemia.case import NetworkCase, load_case
from bohaemia.case.results import record_case
from bohaemia.discretisation import (
    BoundaryFluxes,
    ElasticFiniteVolume,
    ElasticVesselSolver,
    TaperedElasticFiniteVolume,
    UniformGrid,
)
from bohaemia.discretisation._quadratic import QuadraticFiniteVolume
from bohaemia.discretisation._runge_kutta import (
    ARK3,
    ExplicitStepLimitError,
    TimeKnots,
    accept_step,
    step,
)
from bohaemia.discretisation._viscous import ViscousDiffusion
from bohaemia.heart import IdealValve
from bohaemia.network import ElasticNetworkSolver, NetworkSnapshot, NetworkVessel
from bohaemia.vessel import (
    ExponentialWaveSpeedWallLaw,
    FluidFriction,
    SquareRootWallLaw,
    VesselState,
)

if TYPE_CHECKING:
    from collections.abc import Sequence

    from bohaemia.discretisation import VesselSnapshot
    from bohaemia.network import NetworkStep

_MINIMUM_ERROR_REDUCTION = 6
_EXACT_DIFFUSION_TOLERANCE = 1e-9
_VOLUME_TOLERANCE_M3 = 1e-16
_EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'


def _wall_diffusion_error(cell_count: int, *, tapered: bool, cosine: bool) -> float:
    grid = UniformGrid(1, cell_count)
    wall = ExponentialWaveSpeedWallLaw(1, 0, 1, 1, gamma=1)
    taper = 0.2
    operator = (
        TaperedElasticFiniteVolume(grid, lambda x: replace(wall, gamma=1 + taper * x))
        if tapered
        else ElasticFiniteVolume(grid, wall)
    )
    diffusion = ViscousDiffusion(operator)

    def flow(x: float) -> float:
        return 0.1 + cos(pi * x) if cosine else 0.1 + x**2 * (1 - x) ** 2

    def flow_primitive(x: float) -> float:
        if cosine:
            return 0.1 * x + sin(pi * x) / pi
        return 0.1 * x + x**3 / 3 - x**4 / 2 + x**5 / 5

    def diffusion_primitive(x: float) -> float:
        gradient = -pi * sin(pi * x) if cosine else 2 * x * (1 - x) * (1 - 2 * x)
        if tapered:
            return (
                (1 + taper * x) ** 2 * gradient
                - 2 * taper * (1 + taper * x) * flow(x)
                + 2 * taper**2 * flow_primitive(x)
            )
        return (1 + taper * x) * gradient - 2 * taper * flow(x)

    states = []
    exact = []
    h = grid.cell_width
    for x in grid.cell_centres:
        left, right = x - h / 2, x + h / 2
        states.append(
            VesselState(
                (1 + taper * x) ** 2 + (taper * h) ** 2 / 12,
                (flow_primitive(right) - flow_primitive(left)) / h,
            )
        )
        exact.append((diffusion_primitive(right) - diffusion_primitive(left)) / h)
    _, rates = diffusion.stage(tuple(states), 0)
    return max(abs(value - check) for value, check in zip(rates, exact, strict=True))


@pytest.mark.parametrize('tapered', [False, True])
def test_viscous_spatial_order_includes_variable_area_and_boundaries(*, tapered: bool) -> None:
    assert _wall_diffusion_error(24, tapered=tapered, cosine=False) < _EXACT_DIFFUSION_TOLERANCE
    assert _wall_diffusion_error(12, tapered=tapered, cosine=True) > (
        _MINIMUM_ERROR_REDUCTION * _wall_diffusion_error(24, tapered=tapered, cosine=True)
    )


def test_implicit_wall_flow_converges_in_time_and_damps_a_stiff_mode() -> None:
    grid = UniformGrid(1, 12)
    wall = ExponentialWaveSpeedWallLaw(1, 0, 1, 1, gamma=0.6)
    diffusion = ViscousDiffusion(ElasticFiniteVolume(grid, wall))
    initial = tuple(VesselState(1, cos(pi * x)) for x in grid.cell_centres)

    def integrate(count: int) -> tuple[VesselState, ...]:
        def evaluate(
            predictor: tuple[VesselState, ...], diagonal: float
        ) -> tuple[tuple[float, ...], tuple[float, ...], None]:
            _, rates = diffusion.stage(predictor, diagonal)
            return (0.0,) * len(predictor), rates, None

        states = initial
        for i in range(count):
            base = states

            def predict(
                _time: float,
                terms: Sequence[tuple[float, tuple[float, ...]]],
                base: tuple[VesselState, ...] = base,
            ) -> tuple[VesselState, ...]:
                return tuple(
                    VesselState(1, state.flow + fsum(w * rates[j] for w, rates in terms))
                    for j, state in enumerate(base)
                )

            states, _ = step(ARK3, (i / count, (i + 1) / count), predict, evaluate)
        return states

    reference = integrate(128)

    def error(count: int) -> float:
        return max(abs(a.flow - b.flow) for a, b in zip(integrate(count), reference, strict=True))

    assert error(16) > _MINIMUM_ERROR_REDUCTION * error(32)
    damped = integrate(1)
    assert fsum(state.flow**2 for state in damped) < fsum(state.flow**2 for state in initial)


def test_mixed_ventricular_viscous_case_conserves_the_same_aortic_flow(tmp_path: Path) -> None:
    data = json.loads((_EXAMPLES / 'ventricular-inlet.json').read_text())
    data['simulation']['accuracy_order'] = 3
    for vessel in data['vessels'].values():
        vessel['wall']['gamma_pa_s_per_m'] = 100
    path = tmp_path / 'mixed.json'
    path.write_text(json.dumps(data), encoding='utf-8')
    result = record_case(load_case(path), sample_intervals=32)
    (ventricle,) = result.conservation.ventricles.values()
    assert ventricle.outflow_m3 == result.conservation.arteries.inflow_m3
    assert abs(ventricle.residual_m3) < _VOLUME_TOLERANCE_M3
    assert abs(result.conservation.arteries.residual_m3) < _VOLUME_TOLERANCE_M3
    (trace,) = result.ventricles.values()
    assert trace.aortic_events.opening_s
    assert trace.aortic_events.closing_s


def test_event_steps_find_first_switch() -> None:
    root = accept_step(0, 1, lambda t: t, lambda t: (t - 0.3, t - 0.7), (-0.3, -0.7))
    assert root == pytest.approx(0.3, rel=0, abs=1e-9)


def test_stage_cfl_rejection_retries_at_the_shorter_limit() -> None:
    limit = 0.6
    attempts = []

    def trial(end: float) -> float:
        attempts.append(end)
        if end > limit:
            raise ExplicitStepLimitError(limit)
        return end

    assert accept_step(0, 1, trial, lambda _: ()) == limit
    assert attempts == [1, limit]


@pytest.mark.parametrize('gamma', [0.0, 50.0])
@pytest.mark.parametrize('as_network', [False, True])
def test_third_order_cfl_accounts_for_reconstructed_faces(
    gamma: float, *, as_network: bool
) -> None:
    wall = ExponentialWaveSpeedWallLaw(1e-4, 10_000, 5, 1040, gamma=gamma)
    grid = UniformGrid(0.3, 3)
    operator = ElasticFiniteVolume(grid, wall)
    reconstruction = QuadraticFiniteVolume(operator)
    initial = tuple(
        VesselState(
            wall.reference_area,
            0.4
            * wall.reference_area
            * wall.reference_wave_speed
            * (cos(2 * pi * i / 3) - cos(2 * pi * (i + 1) / 3))
            / (2 * pi / 3),
        )
        for i in range(3)
    )
    if as_network:
        network = ElasticNetworkSolver(
            {'tube': NetworkVessel(operator, 'in', 'out')},
            {'in': NetworkInlet(lambda _: 0), 'out': TerminalImpedance.matched(wall)},
            cfl=1,
        )
        accepted: list[NetworkStep] = []
        history = [
            (snapshot.time, snapshot.states['tube'])
            for snapshot in network.solve({'tube': initial}, end_time=0.03, on_step=accepted.append)
        ]
        net_flux = fsum(
            (item.after.time - item.before.time)
            * (item.boundary_fluxes['tube'].inlet.area - item.boundary_fluxes['tube'].outlet.area)
            for item in accepted
        )
        assert len(accepted) == len(history) - 1
    else:
        solver = ElasticVesselSolver(operator, cfl=1)

        def closed_faces(snapshot: VesselSnapshot) -> BoundaryFluxes:
            assert snapshot.face_states is not None
            inlet, outlet = snapshot.face_states
            return BoundaryFluxes(
                operator.physical_flux(VesselState(inlet.area, 0)),
                operator.physical_flux(VesselState(outlet.area, 0)),
            )

        history = [
            (snapshot.time, snapshot.states)
            for snapshot in solver.solve(initial, end_time=0.03, boundary_fluxes=closed_faces)
        ]
        net_flux = 0
    for (start, states), (end, _) in pairwise(history):
        face_speed = max(
            operator.signal_speed(state)
            for cell in reconstruction.reconstruct(states)
            for state in (cell.left, cell.right)
        )
        effective_cfl = (end - start) * face_speed / grid.cell_width
        assert effective_cfl <= 1 + 1e-12
    storage = grid.cell_width * fsum(
        new.area - old.area for old, new in zip(initial, history[-1][1], strict=True)
    )
    assert storage == pytest.approx(net_flux, abs=_VOLUME_TOLERANCE_M3, rel=0)


def test_cfl_control_preserves_admissible_near_limit_states() -> None:
    wall = ExponentialWaveSpeedWallLaw(1e-4, 10_000, 5, 1040, alpha=4)
    grid = UniformGrid(0.24, 5)
    operator = ElasticFiniteVolume(grid, wall)
    upper_area = wall.reference_area * exp(1 / wall.alpha)
    initial = tuple(
        VesselState(upper_area * fraction, 0) for fraction in (0.94, 0.94, 0.985, 0.94, 0.94)
    )
    distal_pressure = wall.pressure(initial[-1].area)
    network = ElasticNetworkSolver(
        {'tube': NetworkVessel(operator, 'in', 'out', FluidFriction(0.4))},
        {'in': NetworkInlet(lambda _: 0), 'out': TerminalImpedance(1e10, distal_pressure)},
        cfl=1,
    )
    accepted: list[NetworkStep] = []
    duration = 0.012
    history = list(network.solve({'tube': initial}, end_time=duration, on_step=accepted.append))
    assert len(history) == len(accepted) + 1
    assert history[-1].time == duration
    reconstruction = QuadraticFiniteVolume(operator)
    for snapshot in history:
        for cell in reconstruction.reconstruct(snapshot.states['tube']):
            assert all(
                0 < state.area < upper_area for state in (cell.left, cell.right, *cell.gauss)
            )


@pytest.mark.parametrize('opens', [0.0, 0.02])
@pytest.mark.parametrize('intervals', [3, 8, 10])
def test_ideal_valve_switch_times_follow_pressure_crossings(opens: float, intervals: int) -> None:
    reference = load_case(_EXAMPLES / 'ventricular-inlet.json')
    heart = reference.solver.nodes['root']
    assert isinstance(heart, VentricularInlet)
    volume = reference.initial.ventricular_states['root'].volume
    closes = 0.04
    duration = closes - opens
    resistance = 3e6
    scale = 1e5

    def atrial_pressure(time: float) -> float:
        elapsed = min(max(time - opens, 0), duration)
        # Integrate the positive part of the prescribed quadratic pressure drop.
        added_volume = scale / resistance * (duration / 2 - elapsed / 3) * elapsed**2
        drop = scale * (time - opens) * (closes - time)
        return heart.ventricle.pressure(time, volume + added_volume) + drop

    inlet = VentricularInlet(
        heart.ventricle, IdealValve(resistance), IdealValve(resistance), atrial_pressure
    )
    wall = SquareRootWallLaw(1e-4, 25_000, 5, 1040)
    operator = ElasticFiniteVolume(UniformGrid(0.6, 5), wall)
    # Limit volume integration error so the analytic closing time is resolved.
    solver = ElasticNetworkSolver(
        {'aorta': NetworkVessel(operator, 'root', 'out')},
        {'root': inlet, 'out': TerminalImpedance(0, wall.reference_pressure)},
        cfl=0.01,
    )
    cells = {'aorta': (VesselState(wall.reference_area, 0),) * operator.grid.cell_count}
    initial = NetworkSnapshot(0, cells, {}, {'root': VentricularInletState(volume)})
    result = record_case(NetworkCase(solver, initial, 0.06, {}), sample_intervals=intervals)
    trace = result.ventricles['root']
    assert trace.mitral_events.opening_s == pytest.approx([opens], rel=0, abs=1e-9)
    assert trace.mitral_events.closing_s == pytest.approx([closes], rel=0, abs=1e-9)
    assert not trace.aortic_events.opening_s
    assert not trace.aortic_events.closing_s


def test_periodic_inlet_flux_uses_the_left_limit_at_a_jump() -> None:
    period = 0.05
    wall = ExponentialWaveSpeedWallLaw(1e-4, 10_000, 4, 1040)
    operator = ElasticFiniteVolume(UniformGrid(0.12, 5), wall)
    network = ElasticNetworkSolver(
        {'aorta': NetworkVessel(operator, 'in', 'out')},
        {
            'in': NetworkInlet(lambda t: (t % period) * 1e-4, TimeKnots((0,), period)),
            'out': TerminalImpedance.matched(wall),
        },
    )
    initial = {'aorta': (VesselState(wall.reference_area, 0),) * operator.grid.cell_count}
    accepted: list[NetworkStep] = []
    list(network.solve(initial, end_time=2 * period, on_step=accepted.append))
    assert period in {step.after.time for step in accepted}
    integrated = fsum(
        (step.after.time - step.before.time) * step.boundary_fluxes['aorta'].inlet.area
        for step in accepted
    )
    assert integrated == pytest.approx(period**2 * 1e-4, abs=1e-16, rel=0)


def test_standalone_third_order_exposes_face_states_at_viscous_stages() -> None:
    wall = ExponentialWaveSpeedWallLaw(1e-4, 10_000, 4, 1040, gamma=100)
    operator = ElasticFiniteVolume(UniformGrid(0.12, 5), wall)
    solver = ElasticVesselSolver(operator)
    boundary = CharacteristicBoundaries(
        operator, lambda t: 1e-4 * t, TerminalImpedance.matched(wall)
    )
    initial = (VesselState(wall.reference_area, 0),) * operator.grid.cell_count
    called = []

    def fluxes(snapshot: VesselSnapshot) -> BoundaryFluxes:
        assert snapshot.face_states is not None
        called.append(snapshot.time)
        return boundary(snapshot)

    snapshots = list(solver.solve(initial, end_time=0.01, boundary_fluxes=fluxes))
    assert len(called) > len(snapshots)
    assert snapshots[-1].states[0].flow > 0

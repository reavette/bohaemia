# ruff: noqa: INP001
"""Separate snapshot recovery from evolution in the coupled root pressure study."""

from bisect import bisect_right
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import pairwise
from math import fsum, sqrt
from sys import stdout
from typing import TYPE_CHECKING, NamedTuple

from bohaemia.boundary_conditions import NetworkInlet
from bohaemia.case import load_case
from bohaemia.case.results import _Recorder, record_case_with_state
from bohaemia.discretisation import ElasticFiniteVolume
from bohaemia.vessel import VesselEnd, VesselState
from tools.wall_viscosity_benchmark import (
    COUPLED_GAMMA,
    EXAMPLE,
    MINIMUM_ORDER,
    SAMPLE_INTERVALS,
    SPATIAL_CFL,
    TEMPORAL_FRACTION_LIMIT,
    VOLUME_LIMIT,
    WINDOW,
    _coupled_case,
    _difference,
    _orders,
)

if TYPE_CHECKING:
    from collections.abc import Mapping

    from bohaemia.case import NetworkCase
    from bohaemia.network import NetworkSnapshot

MESHES = (32, 64, 128, 256)
ROOT_PRESSURE = 'root_pressure_pa'
NEAR_ROOT_M = {'near_2mm': 0.002, 'near_8mm': 0.008}


class RecordedRun(NamedTuple):
    """Public report and the exact accepted snapshots behind its samples."""

    report: dict
    phases: list[NetworkSnapshot]


def restrict(snapshot: NetworkSnapshot, cells: int) -> NetworkSnapshot:
    """Average the aortic cell integrals while retaining clock and lumped states."""
    fine = snapshot.states['aorta']
    stride, remainder = divmod(len(fine), cells)
    if remainder or not stride:
        msg = 'spatial study requires nested meshes'
        raise ValueError(msg)
    states = tuple(
        VesselState(
            fsum(state.area for state in fine[i : i + stride]) / stride,
            fsum(state.flow for state in fine[i : i + stride]) / stride,
        )
        for i in range(0, len(fine), stride)
    )
    return replace(snapshot, states={**snapshot.states, 'aorta': states})


def pressure_components(
    case: NetworkCase, state: NetworkSnapshot, extra_probes: Mapping[str, float] | None = None
) -> dict[str, tuple[float, float]]:
    """Recover elastic and viscous pressures at fixed physical positions."""
    solver = case.solver
    endpoints = solver.instantaneous_boundary_states(state)
    endpoint = endpoints['aorta', VesselEnd.INLET]
    values = {'root': (endpoint.operator.wall.pressure(endpoint.state.area), 0.0)}
    operator = solver.vessels['aorta'].operator
    if not isinstance(operator, ElasticFiniteVolume):
        msg = 'root study requires a uniform aorta'
        raise TypeError(msg)
    width = operator.grid.cell_width
    positions = {**NEAR_ROOT_M, 'midpoint': case.probes['aortic_midpoint'].position_m}
    if extra_probes is not None:
        outlet = endpoints['aorta', VesselEnd.OUTLET]
        values['outlet'] = (outlet.operator.wall.pressure(outlet.state.area), 0.0)
        positions.update(extra_probes)
    for name, x in positions.items():
        index = int(x / width)
        sample, wall = solver.reconstructed_probe_state(
            'aorta', state, (index, x / width - index - 0.5), operator.wall
        )
        values[name] = (
            wall.pressure(sample.area),
            solver.viscous_pressure('aorta', state.states['aorta'], x),
        )
    return values


def pressure_trace(
    case: NetworkCase,
    phases: list[NetworkSnapshot],
    extra_probes: Mapping[str, float] | None = None,
) -> dict:
    """Evaluate pressure on a phase clock from either evolved or restricted states."""
    observations = [pressure_components(case, phase, extra_probes) for phase in phases]
    components = {
        name: {
            'elastic_pa': [state[name][0] for state in observations],
            'viscous_pa': [state[name][1] for state in observations],
        }
        for name in observations[0]
    }
    return {
        'time_s': [p.time for p in phases],
        'pressure_components': components,
        'traces_si': {
            f'{name}_pressure_pa': [
                a + b for a, b in zip(fields['elastic_pa'], fields['viscous_pa'], strict=True)
            ]
            for name, fields in components.items()
        },
    }


def record(
    case: NetworkCase,
    *,
    times: list[float] | None = None,
    extra_probes: Mapping[str, float] | None = None,
) -> RecordedRun:
    """Record common pressure traces using the solver's exact sample stops."""
    phases: list[NetworkSnapshot] = []
    if times is None:
        result, _ = record_case_with_state(
            case, sample_intervals=SAMPLE_INTERVALS, on_phase=phases.append
        )
    else:
        recorder = _Recorder(case, times)
        sample_times = set(times)
        final = case.initial
        for final in case.solve(time_stops=times[1:-1], on_step=recorder.accept):
            if final.time in sample_times:
                phases.append(final)
        result = recorder.finish(final)
    if result.time_s != [phase.time for phase in phases]:
        msg = 'accepted phases do not match the root study sample clock'
        raise ValueError(msg)
    report = pressure_trace(case, phases, extra_probes)
    report['traces_si']['root_flow_m3_per_s'] = [
        sample.flow_m3_per_s for sample in result.probes['root'].samples
    ]
    if trace := result.ventricles.get('root'):
        report['traces_si']['ventricular_volume_m3'] = [
            sample.volume_m3 for sample in trace.samples
        ]
    budget = result.conservation
    if budget.network is None:
        msg = 'root study requires a whole-network volume balance'
        raise ValueError(msg)
    report.update(
        cells=case.solver.vessels['aorta'].operator.grid.cell_count,
        cfl=case.solver.cfl,
        accepted_steps=result.accepted_steps,
        valve_events=[
            time
            for ventricle in result.ventricles.values()
            for events in (ventricle.aortic_events, ventricle.mitral_events)
            for time in (*events.opening_s, *events.closing_s)
        ],
        volume_residual_m3={
            'network': budget.network.residual_m3,
            'arteries': budget.arteries.residual_m3,
            **{name: row.residual_m3 for name, row in budget.ventricles.items()},
            **{name: row.residual_m3 for name, row in budget.windkessels.items()},
        },
    )
    return RecordedRun(report, phases)


def decompose(coarse: dict, projected: dict, fine: dict) -> dict:
    """Split the signed pressure differences before computing RMS."""
    if coarse['time_s'] != projected['time_s'] or projected['time_s'] != fine['time_s']:
        msg = 'pressure decomposition requires identical phase clocks'
        raise ValueError(msg)
    comparisons = {}
    for name, projected_values in projected['traces_si'].items():
        recovery, evolution, total = [], [], []
        for a, b, c in zip(
            coarse['traces_si'][name], projected_values, fine['traces_si'][name], strict=True
        ):
            recovery.append(b - c)
            evolution.append(a - b)
            total.append(a - c)
        terms = {'recovery': recovery, 'evolution': evolution, 'total': total}
        comparisons[name] = {
            'signed_pa': terms,
            'rms_pa': {
                key: sqrt(fsum(value**2 for value in values) / len(values))
                for key, values in terms.items()
            },
        }
    return comparisons


def _checks(runs: list[dict]) -> dict[str, bool]:
    return {
        'window_is_switch_free': not any(run['valve_events'] for run in runs),
        'volume_meets_limit': all(
            abs(value) <= VOLUME_LIMIT
            for run in runs
            for value in run['volume_residual_m3'].values()
        ),
    }


def _progress(gamma: float, message: str) -> None:
    stdout.write(f'Gamma {gamma:g}: {message}\n')
    stdout.flush()


def _prescribed_replay(cases: list[NetworkCase], coupled: dict, mesh_error: float) -> dict:
    source = cases[-1]
    dense_case = replace(source, solver=replace(source.solver, cfl=SPATIAL_CFL / 2))
    times, flows = [], []
    for state in dense_case.solve():
        times.append(state.time)
        endpoint = dense_case.solver.instantaneous_boundary_states(state)['aorta', VesselEnd.INLET]
        flows.append(endpoint.state.flow)

    def flow_at(time: float) -> float:
        i = min(max(bisect_right(times, time) - 1, 0), len(times) - 2)
        weight = (time - times[i]) / (times[i + 1] - times[i])
        return flows[i] + weight * (flows[i + 1] - flows[i])

    def replay(case: NetworkCase) -> dict:
        nodes = {**case.solver.nodes, 'root': NetworkInlet(flow_at)}
        return record(
            replace(
                case,
                solver=replace(case.solver, nodes=nodes),
                initial=replace(case.initial, ventricular_states={}),
            )
        ).report

    finest = replay(source)
    values = coupled['traces_si'][ROOT_PRESSURE]
    replayed = finest['traces_si'][ROOT_PRESSURE]
    error = sqrt(fsum((a - b) ** 2 for a, b in zip(values, replayed, strict=True)) / len(values))
    limit = TEMPORAL_FRACTION_LIMIT * mesh_error
    checks = _checks([finest])
    data = {
        'status': 'inconclusive',
        'source_samples': len(times),
        'finest_coupled_difference_pa': error,
        'self_replay_limit_pa': limit,
        'finest_replay': finest,
        'checks': checks,
    }
    if error <= limit and all(checks.values()):
        runs = [*(replay(case) for case in cases[:-1]), finest]
        errors = [_difference(a, b) for a, b in pairwise(runs)]
        data.update(
            status='verified' if all(_checks(runs).values()) else 'inconclusive',
            checks=_checks(runs),
            runs=runs,
            spatial_rms_si=errors,
            spatial_observed_order=_orders(errors),
        )
    return data


def _study(gamma: float) -> dict:
    base = load_case(EXAMPLE)
    _progress(gamma, f'warming {MESHES[-1]} cells to {WINDOW[0]:g} s')
    start = deque(_coupled_case(base, MESHES[-1], SPATIAL_CFL, gamma=gamma).solve(), maxlen=1)[0]
    cases = [
        replace(
            _coupled_case(base, cells, SPATIAL_CFL, gamma=gamma),
            initial=restrict(start, cells),
            end_time=WINDOW[1],
        )
        for cells in MESHES
    ]
    recorded = []
    for n, case in zip(MESHES, cases, strict=True):
        _progress(gamma, f'recording {n} cells')
        recorded.append(record(case))
    runs = [entry.report for entry in recorded]
    finest = cases[-1]
    half = record(replace(finest, solver=replace(finest.solver, cfl=SPATIAL_CFL / 2))).report
    spatial = [_difference(a, b) for a, b in pairwise(runs)]
    temporal = _difference(runs[-1], half)
    orders = _orders(spatial)
    accepted = _checks([*runs, half])
    half_cfl = {
        key: value <= TEMPORAL_FRACTION_LIMIT * spatial[-1][key] for key, value in temporal.items()
    }
    decompositions = {}
    for n, case, run in zip(MESHES[:-1], cases[:-1], runs[:-1], strict=True):
        projected = pressure_trace(case, [restrict(phase, n) for phase in recorded[-1].phases])
        decompositions[n] = decompose(run, projected, runs[-1])
    order = orders[-1][ROOT_PRESSURE]
    replay = {'status': 'not_needed'}
    controls_valid = all(accepted.values()) and all(half_cfl.values())
    if not controls_valid:
        replay = {'status': 'invalid_controls'}
    elif gamma and order is not None and order < MINIMUM_ORDER:
        _progress(gamma, 'checking the prescribed-flow replay')
        replay = _prescribed_replay(cases, runs[-1], spatial[-1][ROOT_PRESSURE])
    return {
        'gamma_pa_s_per_m': gamma,
        'runs': runs,
        'finest_half_cfl_run': half,
        'spatial_rms_si': spatial,
        'spatial_observed_order': orders,
        'finest_half_cfl_rms_si': temporal,
        'half_cfl_meets_limit': half_cfl,
        'checks': accepted,
        'pressure_decomposition_against_finest': decompositions,
        'prescribed_replay': replay,
    }


def root_spatial_study() -> dict:
    """Run elastic and viscous cases independently on the same grid hierarchy."""
    with ProcessPoolExecutor(max_workers=2) as pool:
        groups = list(pool.map(_study, (0.0, COUPLED_GAMMA)))
    return {
        'schema_version': 1,
        'window_s': WINDOW,
        'mesh_cells': MESHES,
        'sample_intervals': SAMPLE_INTERVALS,
        'near_root_positions_m': NEAR_ROOT_M,
        'limits': {
            'minimum_observed_order': MINIMUM_ORDER,
            'max_temporal_fraction': TEMPORAL_FRACTION_LIMIT,
            'volume_m3': VOLUME_LIMIT,
        },
        'groups': groups,
    }

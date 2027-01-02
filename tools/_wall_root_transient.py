# ruff: noqa: INP001
"""Trace restart transients and frozen spatial rate defects in the viscous aorta."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from itertools import pairwise
from math import fsum, sqrt
from sys import stdout
from typing import TYPE_CHECKING, NamedTuple

from bohaemia.case import load_case
from tools._wall_root_spatial import NEAR_ROOT_M, _checks, record, restrict
from tools._wall_transient_checkpoints import (
    CHECKPOINTS,
    MESHES,
    WARM_PHASES,
    load_warm_states,
    prepare,
)
from tools.adan56_cardiac import _checkpoint
from tools.wall_viscosity_benchmark import (
    COUPLED_GAMMA,
    EXAMPLE,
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
    from pathlib import Path

    from bohaemia.case import NetworkCase
    from bohaemia.network import NetworkSnapshot

END_TIME = 0.155
SAMPLE_STEP_S = 0.00025
# Both clocks fit one integer grid, so coincident stops are scheduled only once.
TICKS_PER_SECOND = 32_000
DENSE_TICKS = round(SAMPLE_STEP_S * TICKS_PER_SECOND)
ORIGINAL_TICKS = tuple(
    round((WINDOW[0] + (WINDOW[1] - WINDOW[0]) * i / SAMPLE_INTERVALS) * TICKS_PER_SECOND)
    for i in range(SAMPLE_INTERVALS + 1)
)
RATE_TIMES = (0.120, 0.1325, 0.145)
ARRIVAL_HALF_WINDOW_S = 0.002
MODES = {
    'matched': WARM_PHASES[1],
    'independent': WARM_PHASES[1],
    'earlier_matched': WARM_PHASES[0],
}


class Trial(NamedTuple):
    """A mesh, restart family, CFL and end time."""

    cells: int
    mode: str
    cfl: float = SPATIAL_CFL
    end: float = END_TIME


def sample_times(start: float, end: float) -> list[float]:
    """Combine the 0.25 ms clock with the original 17 benchmark phases."""
    first, last = (round(time * TICKS_PER_SECOND) for time in (start, end))
    dense = set(range(first, last + 1, DENSE_TICKS))
    original = {tick for tick in ORIGINAL_TICKS if first <= tick <= last}
    return [tick / TICKS_PER_SECOND for tick in sorted(dense | original | {last})]


def _rates(case: NetworkCase, phase: NetworkSnapshot) -> dict[str, list[float]]:
    transport, diffusion, _ = case.solver._coupled_rates(phase, 0.0, 0.0)  # noqa: SLF001
    return {
        'area_transport_m2_per_s': [rate.area for rate in transport.cells['aorta']],
        'flow_transport_m3_per_s2': [rate.flow for rate in transport.cells['aorta']],
        'flow_viscous_m3_per_s2': [rate.flow for rate in diffusion.cells['aorta']],
    }


def rate_defects(coarse: dict[str, list[float]], fine: dict[str, list[float]]) -> dict:
    """Subtract volume-averaged fine rates before taking any norms."""
    defects = {}
    for name, values in coarse.items():
        stride, remainder = divmod(len(fine[name]), len(values))
        if remainder or not stride:
            msg = 'rate comparison requires nested meshes'
            raise ValueError(msg)
        defects[name] = [
            value - fsum(fine[name][i * stride : (i + 1) * stride]) / stride
            for i, value in enumerate(values)
        ]
    defects['flow_total_m3_per_s2'] = [
        a + b
        for a, b in zip(
            defects['flow_transport_m3_per_s2'], defects['flow_viscous_m3_per_s2'], strict=True
        )
    ]
    return defects


def _instantaneous_defects(case: NetworkCase, phase: NetworkSnapshot) -> dict:
    fine_rates = _rates(case, phase)
    rows = {}
    for cells in MESHES[:-1]:
        coarse_case = _coupled_case(case, cells, SPATIAL_CFL)
        coarse_rates = _rates(coarse_case, restrict(phase, cells))
        defects = rate_defects(coarse_rates, fine_rates)
        end = cells // 8
        regions = {
            'inlet': slice(None, end),
            'interior': slice(end, -end),
            'outlet': slice(-end, None),
        }
        width = coarse_case.solver.vessels['aorta'].operator.grid.cell_width
        rows[cells] = {
            'cell_centres_m': [(i + 0.5) * width for i in range(cells)],
            'signed_coarse_minus_averaged_fine_si': defects,
            'regions_si': {
                region: {
                    name: {
                        'signed_mean': fsum(values[indices]) / len(values[indices]),
                        'rms': sqrt(fsum(v**2 for v in values[indices]) / len(values[indices])),
                        'maximum_absolute': max(map(abs, values[indices])),
                    }
                    for name, values in defects.items()
                }
                for region, indices in regions.items()
            },
        }
    return rows


def _positions(case: NetworkCase) -> dict[str, float]:
    length = case.solver.vessels['aorta'].operator.grid.length
    return {'outlet_8mm': length - 0.008, 'outlet_2mm': length - 0.002}


def _run(trial: Trial, directory: Path) -> dict:
    stdout.write(
        f'{trial.mode}: {trial.cells} cells at CFL {trial.cfl:g} through {trial.end:g} s\n'
    )
    stdout.flush()
    cells = trial.cells if trial.mode == 'independent' else MESHES[-1]
    start = load_warm_states(directory, cells)[MODES[trial.mode]]
    base = _coupled_case(load_case(EXAMPLE), trial.cells, trial.cfl)
    case = replace(base, initial=restrict(start, trial.cells), end_time=trial.end)
    run = record(case, times=sample_times(start.time, trial.end), extra_probes=_positions(case))
    report = run.report
    if trial == Trial(MESHES[-1], 'matched'):
        report['instantaneous_rate_defects'] = {
            phase.time: _instantaneous_defects(case, phase)
            for phase in run.phases
            if phase.time in RATE_TIMES
        }
    if trial.cells == MESHES[0] and trial.mode == 'matched':
        # Serialize only the stop-control snapshot. The network state itself is read-only.
        phase = next(phase for phase in run.phases if phase.time == WINDOW[1])
        report['stop_control_state'] = _checkpoint(phase)
    stdout.write(
        f'Finished {trial.mode}: {trial.cells} cells at CFL {trial.cfl:g} through {trial.end:g} s\n'
    )
    stdout.flush()
    return report


def _at_times(run: dict, times: list[float]) -> dict:
    lookup = {time: i for i, time in enumerate(run['time_s'])}
    return {
        'time_s': times,
        'traces_si': {
            name: [values[lookup[t]] for t in times] for name, values in run['traces_si'].items()
        },
    }


def _pressure_windows(finest: dict) -> dict[str, list[float]]:
    dense = [
        tick / TICKS_PER_SECOND
        for tick in range(ORIGINAL_TICKS[0], ORIGINAL_TICKS[-1] + 1, DENSE_TICKS)
    ]
    return {
        'original_inclusive': [tick / TICKS_PER_SECOND for tick in ORIGINAL_TICKS],
        'original_interior': [tick / TICKS_PER_SECOND for tick in ORIGINAL_TICKS[1:-1]],
        'dense_inclusive': dense,
        'dense_interior': dense[1:-1],
        'through_155ms': [time for time in finest['time_s'] if time >= WINDOW[0]],
    }


def _metrics(runs: list[dict], half: dict) -> dict:
    results = {}
    for name, times in _pressure_windows(runs[-1]).items():
        phases = [_at_times(run, times) for run in runs]
        mesh = [_difference(a, b) for a, b in pairwise(phases)]
        temporal = _difference(phases[-1], _at_times(half, times))
        results[name] = {
            'time_s': times,
            'spatial_rms_si': mesh,
            'observed_order': _orders(mesh),
            'half_cfl_rms_si': temporal,
            'half_cfl_meets_limit': {
                key: value <= TEMPORAL_FRACTION_LIMIT * mesh[-1][key]
                for key, value in temporal.items()
            },
        }
    return results


def _signed_pressure_difference(coarse: dict, fine: dict, times: list[float]) -> dict:
    left, right = (_at_times(run, times)['traces_si'] for run in (coarse, fine))
    return {
        name: [a - b for a, b in zip(values, right[name], strict=True)]
        for name, values in left.items()
        if name.endswith('_pressure_pa')
    }


def _arrival_peaks(runs: list[dict], positions: dict[str, float], speed: float) -> dict:
    times = runs[-1]['time_s']
    finest_pair = _signed_pressure_difference(runs[-2], runs[-1], times)
    peaks = {}
    for station, position in positions.items():
        expected = times[0] + (positions['outlet'] - position) / speed
        values = finest_pair[f'{station}_pressure_pa']
        candidates = (
            i for i, time in enumerate(times) if abs(time - expected) <= ARRIVAL_HALF_WINDOW_S
        )
        index = max(candidates, key=lambda i: abs(values[i]))
        peaks[station] = {
            'reference_arrival_s': expected,
            'peak_time_s': times[index],
            'signed_128_minus_256_pa': values[index],
        }
    return peaks


def root_transient_study(directory: Path = CHECKPOINTS) -> dict:
    """Collect restart, time-stepping and instantaneous spatial controls."""
    prepare(directory)
    finest, coarsest = MESHES[-1], MESHES[0]
    families = {
        mode: [
            Trial(cells, 'matched' if mode == 'independent' and cells == finest else mode)
            for cells in MESHES
        ]
        for mode in MODES
    }
    halves = {
        mode: Trial(finest, family[-1].mode, SPATIAL_CFL / 2) for mode, family in families.items()
    }
    early_stop = Trial(coarsest, 'matched', end=WINDOW[1])
    trials = {
        *halves.values(),
        early_stop,
        *(trial for family in families.values() for trial in family),
    }
    with ProcessPoolExecutor(max_workers=4) as pool:
        jobs = {
            trial: pool.submit(_run, trial, directory)
            for trial in sorted(trials, key=lambda trial: (-trial.cells, trial.cfl, trial.mode))
        }
        reports = {trial: job.result() for trial, job in jobs.items()}
    continued = reports[Trial(coarsest, 'matched')]
    stopped = reports[early_stop]
    stop_comparison = {
        'cells': coarsest,
        'time_s': WINDOW[1],
        'snapshot_equal': continued.pop('stop_control_state') == stopped.pop('stop_control_state'),
        'recorded_prefix_equal': _at_times(continued, stopped['time_s'])
        == _at_times(stopped, stopped['time_s']),
    }
    rate_defect = reports[Trial(finest, 'matched')].pop('instantaneous_rate_defects')
    base = load_case(EXAMPLE)
    operator = base.solver.vessels['aorta'].operator
    speed = operator.wall.wave_speed(operator.wall.reference_area)
    positions = {
        'root': 0.0,
        **NEAR_ROOT_M,
        'midpoint': base.probes['aortic_midpoint'].position_m,
        **_positions(base),
        'outlet': operator.grid.length,
    }
    restart_families = {}
    for mode, family in families.items():
        runs = [reports[trial] for trial in family]
        half = reports[halves[mode]]
        restart_families[mode] = {
            'restart_time_s': MODES[mode],
            'runs': runs,
            'finest_half_cfl': half,
            'windows': _metrics(runs, half),
            'outlet_distance_arrival_peaks': _arrival_peaks(runs, positions, speed),
        }
    return {
        'schema_version': 1,
        'gamma_pa_s_per_m': COUPLED_GAMMA,
        'mesh_cells': MESHES,
        'dense_sample_step_s': SAMPLE_STEP_S,
        'sample_end_s': END_TIME,
        'positions_m': positions,
        'arrival_reference_speed_m_per_s': speed,
        'arrival_search_half_window_s': ARRIVAL_HALF_WINDOW_S,
        'limits': {'volume_m3': VOLUME_LIMIT, 'max_temporal_fraction': TEMPORAL_FRACTION_LIMIT},
        'checks': _checks(list(reports.values())),
        'stop_control': stop_comparison,
        'instantaneous_rate_defects': {
            'end_region_length_fraction': 0.125,
            'phases_s': rate_defect,
        },
        'restart_families': restart_families,
    }

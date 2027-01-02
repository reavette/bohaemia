from dataclasses import replace
from typing import TYPE_CHECKING

from bohaemia.case import load_case
from tools._wall_root_spatial import record
from tools._wall_root_transient import (
    END_TIME,
    ORIGINAL_TICKS,
    TICKS_PER_SECOND,
    _positions,
    rate_defects,
    sample_times,
)
from tools._wall_transient_checkpoints import (
    WARM_PHASES,
    _prepare_one,
    checkpoint_inputs,
    load_warm_states,
)
from tools.wall_viscosity_benchmark import EXAMPLE, SPATIAL_CFL, WINDOW, _coupled_case

if TYPE_CHECKING:
    from pathlib import Path


def test_sample_clock_combines_both_grids_and_preserves_the_stop_prefix() -> None:
    early = sample_times(WARM_PHASES[0], END_TIME)
    late = sample_times(WINDOW[0], END_TIME)
    stopped = sample_times(*WINDOW)
    assert [time for time in early if time >= WINDOW[0]] == late
    assert [time for time in late if time <= WINDOW[1]] == stopped
    assert {tick / TICKS_PER_SECOND for tick in ORIGINAL_TICKS} <= set(stopped)
    assert {tick / 4000 for tick in range(480, 581)} <= set(stopped)
    assert stopped == sorted(set(stopped))


def test_warm_state_round_trips_and_exact_stop_matches_continued_case(tmp_path: Path) -> None:
    inputs = checkpoint_inputs()
    _prepare_one(8, tmp_path, inputs)
    warm = load_warm_states(tmp_path, 8)
    assert list(warm) == list(WARM_PHASES)
    base = _coupled_case(load_case(EXAMPLE), 8, SPATIAL_CFL)
    expected = {
        phase.time: phase
        for phase in base.solve(time_stops=WARM_PHASES[:-1])
        if phase.time in WARM_PHASES
    }
    assert warm == expected
    path = tmp_path / '8.json'
    initial_mtime = path.stat().st_mtime_ns
    _prepare_one(8, tmp_path, inputs)
    assert path.stat().st_mtime_ns == initial_mtime

    positions = _positions(base)
    case = replace(base, initial=warm[WINDOW[0]], end_time=WINDOW[1])
    stopped = record(case, times=sample_times(*WINDOW), extra_probes=positions)
    continued = record(
        replace(case, end_time=END_TIME),
        times=sample_times(WINDOW[0], END_TIME),
        extra_probes=positions,
    )
    assert stopped.phases == continued.phases[: len(stopped.phases)]
    assert stopped.report['time_s'][-1] == WINDOW[1]
    assert set(stopped.report['pressure_components']) == {
        'root',
        'near_2mm',
        'near_8mm',
        'midpoint',
        'outlet_8mm',
        'outlet_2mm',
        'outlet',
    }
    for name, values in stopped.report['traces_si'].items():
        assert values == continued.report['traces_si'][name][: len(values)]


def test_rate_defects_cancel_after_signed_conservative_restriction() -> None:
    fine = {
        'area_transport_m2_per_s': [1.0, 5.0, 0.0, 2.0],
        'flow_transport_m3_per_s2': [3.0, -3.0, 0.0, 2.0],
        'flow_viscous_m3_per_s2': [-2.0, 0.0, 0.0, 2.0],
    }
    coarse = {
        'area_transport_m2_per_s': [3.0, 2.0],
        'flow_transport_m3_per_s2': [1.0, -1.0],
        'flow_viscous_m3_per_s2': [-2.0, 4.0],
    }
    assert rate_defects(coarse, fine) == {
        'area_transport_m2_per_s': [0.0, 1.0],
        'flow_transport_m3_per_s2': [1.0, -2.0],
        'flow_viscous_m3_per_s2': [-1.0, 3.0],
        'flow_total_m3_per_s2': [0.0, 1.0],
    }

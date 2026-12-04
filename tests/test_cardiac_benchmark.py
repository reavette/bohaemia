import json
from itertools import pairwise

import pytest

from tools.cardiac_benchmark import ASSETS, decode_state, make_benchmark, measure_beat, read_inputs

SETTINGS = read_inputs()
CASES = json.loads((ASSETS / 'cardiac-benchmark-traces.json').read_text(encoding='utf-8'))['cases']
EVENTS_PER_VALVE = 2
ABSOLUTE_TRACE_TOLERANCES = {
    'time_s': 1e-12,
    'lv_volume_m3': 1e-12,
    'lv_pressure_pa': 1e-5,
    'aortic_flow_m3_per_s': 1e-12,
    'mitral_flow_m3_per_s': 1e-12,
    'aortic_pressure_pa': 1e-5,
    'aortic_velocity_m_per_s': 1e-8,
    'aortic_wave_speed_m_per_s': 1e-8,
    'capacitor_pressure_pa': 1e-5,
    'aortic_opening': 1e-8,
    'mitral_opening': 1e-8,
    'forward_pressure_pa': 1e-5,
    'forward_intensity_w_per_m2_per_s2': 1e-3,
}


@pytest.mark.parametrize('name', CASES)
def test_cardiac_benchmark_replays_full_beat_from_checkpoint(name: str) -> None:
    reference = CASES[name]
    finest = reference['refinements'][-1]
    model = make_benchmark(SETTINGS, name, finest['cfl'])
    beat = measure_beat(model, decode_state(reference['restart']), SETTINGS['protocol'])

    for key, values in beat.traces.items():
        assert values == pytest.approx(
            reference['traces_si'][key], rel=2e-6, abs=ABSOLUTE_TRACE_TOLERANCES[key]
        ), key
    for key, events in beat.events_s.items():
        assert len(events) == EVENTS_PER_VALVE, key
        assert events == pytest.approx(reference['events_s'][key], rel=0, abs=1e-7), key
    assert beat.metrics == pytest.approx(finest['metrics'], abs=1e-5)
    for key, limit in SETTINGS['periodicity_limits'].items():
        assert abs(beat.periodic_residuals[key]) <= limit, key


@pytest.mark.parametrize('name', CASES)
def test_cardiac_reference_settles_and_refines(name: str) -> None:
    coarse, medium, fine = CASES[name]['refinements']
    for run in (coarse, medium, fine):
        for key, limit in SETTINGS['periodicity_limits'].items():
            assert abs(run['periodic_residuals'][key]) <= limit, (run['cfl'], key)
    for a, b in pairwise((coarse, medium, fine)):
        assert a['maximum_timestep_s'] > b['maximum_timestep_s']
    for key, limit in SETTINGS['refinement_limits'].items():
        assert medium['errors_against_finest'][key] <= limit, key
    for key in ('lv_volume_rms_ml', 'lv_pressure_rms_mmhg', 'aortic_flow_rms_ml_per_s'):
        assert medium['errors_against_finest'][key] < coarse['errors_against_finest'][key], key


def test_compensated_cases_preserve_output_and_shift_the_forward_pressure_peak() -> None:
    normal = CASES['normal']['refinements'][-1]['metrics']
    reduced = CASES['reduced_contractility']['refinements'][-1]['metrics']
    target = SETTINGS['cases']['normal']['published']['stroke_volume_ml']

    assert normal['net_aortic_volume_ml'] == pytest.approx(target, abs=0.25)
    assert reduced['net_aortic_volume_ml'] == pytest.approx(target, abs=0.25)
    assert normal['end_diastolic_volume_ml'] < reduced['end_diastolic_volume_ml']
    assert normal['peak_aortic_flow_ml_per_s'] > reduced['peak_aortic_flow_ml_per_s']
    assert (
        normal['peak_forward_pressure_after_ejection_ms']
        < (reduced['peak_forward_pressure_after_ejection_ms'])
    )

import json
from typing import TYPE_CHECKING

import pytest

from bohaemia.case import load_case
from bohaemia.case._json import read_document
from bohaemia.case._schema import CaseInput
from bohaemia.case.results import record_case
from tools._benchmark_io import checksum
from tools._cardiac_inputs import CardiacTraces
from tools._uniform_wave import smooth_wave
from tools.adan56_benchmark import QUANTITIES, SOURCE, _errors, _recipe_case
from tools.cardiac_benchmark import decode_state, make_benchmark, measure_beat, read_inputs
from tools.reference_fixtures import Recipe, adan56_trace

if TYPE_CHECKING:
    from pathlib import Path

ASSETS = SOURCE.parent
REFERENCE = json.loads((ASSETS / 'third-order.json').read_bytes())
CARDIAC = CardiacTraces.model_validate(REFERENCE['cardiac']).cases
RECIPE = read_document(Recipe, ASSETS / 'third-order-recipe.json')
VOLUME_TOLERANCE_M3 = 1e-14


def test_third_order_smooth_wave_matches_reference() -> None:
    assert [saved['cells'] for saved in REFERENCE['uniform_tube']] == RECIPE.uniform_cells
    for saved in REFERENCE['uniform_tube']:
        fresh = smooth_wave(saved['cells'])
        assert fresh['flow_m3_per_s'] == pytest.approx(saved['flow_m3_per_s'], abs=1e-12)
        assert fresh['analytical_flow_m3_per_s'] == pytest.approx(
            saved['analytical_flow_m3_per_s'], abs=1e-12
        )


def test_third_order_adan56_short_replay(tmp_path: Path) -> None:
    saved = REFERENCE['adan56']
    case_path = tmp_path / 'adan56.json'
    case = CaseInput.model_validate(_recipe_case(RECIPE.adan56)).model_dump()
    expected = CaseInput.model_validate(saved['case']).model_dump()
    for name, vessel in case['vessels'].items():
        for side in ('wall', 'outlet_wall'):
            old_wall = expected['vessels'][name][side]
            actual_wall = vessel[side]
            if old_wall is None or actual_wall is None:
                continue
            # The area and wave speed are derived on the host platform.
            for field in ('reference_area_m2', 'reference_wave_speed_m_per_s'):
                assert actual_wall[field] == pytest.approx(old_wall[field], rel=1e-14, abs=0)
                old_wall[field] = actual_wall[field]
    assert case == expected
    case_path.write_text(json.dumps(saved['case']), encoding='utf-8')
    result = record_case(load_case(case_path), sample_intervals=RECIPE.adan56.sample_intervals)
    replay = adan56_trace(result)
    assert replay['time_s'] == saved['replay']['time_s']
    for name, probe in replay['probes'].items():
        expected = saved['replay']['probes'][name]
        assert (probe['vessel'], probe['position_m']) == (
            expected['vessel'],
            expected['position_m'],
        )
        assert probe['pressure_pa'] == pytest.approx(expected['pressure_pa'], abs=1e-5, rel=0)
        assert probe['flow_m3_per_s'] == pytest.approx(expected['flow_m3_per_s'], abs=1e-12, rel=0)
    assert result.conservation.network is not None
    assert abs(result.conservation.network.residual_m3) <= VOLUME_TOLERANCE_M3


@pytest.mark.parametrize('name', CARDIAC)
def test_third_order_cardiac_restart(name: str) -> None:
    settings = read_inputs()
    saved = CARDIAC[name]
    model = make_benchmark(settings, name, saved.refinements[-1].cfl, accuracy_order=3)
    beat = measure_beat(model, decode_state(saved.restart), settings.protocol)
    for key, values in beat.traces.items():
        # Use the checked trace precision and compare small signed flows near zero as well.
        assert values == pytest.approx(saved.traces_si[key], rel=2e-6, abs=1e-12), key
    for valve, events in beat.events_s.items():
        assert events == pytest.approx(saved.events_s[valve], abs=1e-7, rel=0)
    for key, limit in settings.periodicity_limits.items():
        assert abs(beat.periodic_residuals[key]) <= limit, key
    for key, limit in settings.refinement_limits.items():
        assert saved.refinements[-2].errors_against_finest[key] <= limit, key
    assert beat.conservation is not None
    assert max(map(abs, beat.conservation.values())) <= VOLUME_TOLERANCE_M3
    assert beat.conservation == pytest.approx(saved.refinements[-1].conservation, abs=1e-12)


def test_archived_adan56_refinement() -> None:
    saved = json.loads((SOURCE / 'third-order-reference.json').read_bytes())
    published = json.loads((SOURCE / 'fvm-reference.json').read_bytes())
    assert saved['passes']
    assert saved['provenance']['reference_sha256'] == checksum(SOURCE / 'fvm-reference.json')
    periodicity = saved['runs'][-2]['periodicity_rms_si']
    assert periodicity['pressure_pa'] <= saved['recipe']['pressure_periodicity_pa']
    assert periodicity['flow_m3_per_s'] <= saved['recipe']['flow_periodicity_m3_per_s']
    assert saved['phase_s'] == published['time_s']
    for field in QUANTITIES:
        assert saved['half_cfl_rms_si'][field] <= 0.1 * saved['successive_mesh_rms_si'][-1][field]
        for name, trace in saved['fine_probes_si'].items():
            metrics = _errors(saved['phase_s'], published['probes'][name][field], trace[field])
            assert metrics == pytest.approx(saved['published_errors_si'][name][field])
    assert max(run['maximum_residual_m3'] for run in saved['runs']) <= VOLUME_TOLERANCE_M3

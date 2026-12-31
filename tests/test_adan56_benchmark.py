import json
from dataclasses import replace
from pathlib import Path

import pytest

from bohaemia.boundary_conditions import NetworkInlet, WindkesselOutlet
from bohaemia.case import load_case
from bohaemia.case._json import read_document
from bohaemia.case._schema import CaseInput, SquareRootWallInput
from bohaemia.case.results import record_case
from tools._benchmark_io import write_json
from tools.adan56_benchmark import (
    PROBES,
    SOURCE,
    SOURCE_DOI,
    _linear,
    _recipe_case,
    _Recipes,
    compare_files,
    validate_controls,
    validate_run,
)

EXAMPLE = Path(__file__).resolve().parents[1] / 'examples' / 'adan56.json'
SEGMENTS = 77
OUTLETS = 31
VOLUME_TOLERANCE_M3 = 1e-14


def test_adan56_recipes_keep_the_original_case_and_the_order_control_mesh() -> None:
    recipes = read_document(_Recipes, SOURCE / 'recipes.json')
    generated = CaseInput.model_validate(_recipe_case(recipes.verification.fine))
    original = read_document(CaseInput, EXAMPLE)
    assert generated.simulation == original.simulation
    assert generated.nodes == original.nodes
    assert generated.probes == original.probes
    assert generated.vessels.keys() == original.vessels.keys()
    for name, vessel in generated.vessels.items():
        expected = original.vessels[name]
        assert vessel.cells == expected.cells
        assert isinstance(vessel.wall, SquareRootWallInput)
        assert isinstance(expected.wall, SquareRootWallInput)
        assert vessel.wall.reference_wave_speed_m_per_s == pytest.approx(
            expected.wall.reference_wave_speed_m_per_s, rel=1e-14
        )
    fine = _recipe_case(recipes.order_comparison.fine)
    control = _recipe_case(recipes.order_comparison.first_order)
    assert fine['vessels'] == control['vessels']
    assert fine['nodes'] == control['nodes']
    assert fine['probes'] == control['probes']
    assert control['simulation'] == {
        'start_time_s': 0,
        'end_time_s': 8,
        'cfl': 0.8,
        'accuracy_order': 1,
    }


def test_adan56_case_repeats_published_inflow_and_conserves_volume() -> None:
    case = load_case(EXAMPLE)
    assert len(case.solver.vessels) == SEGMENTS
    assert sum(isinstance(node, WindkesselOutlet) for node in case.solver.nodes.values()) == OUTLETS
    assert set(case.probes) == set(PROBES)
    inlet = case.solver.nodes['0']
    assert isinstance(inlet, NetworkInlet)
    phase = 0.128492
    assert inlet.flow(phase) == pytest.approx(572.734e-6)
    assert inlet.flow(phase + 1) == pytest.approx(inlet.flow(phase))
    assert inlet.flow(1) == 0

    result = record_case(replace(case, end_time=0.06), sample_intervals=4)
    assert result.conservation.arteries.inflow_m3 > 0
    assert result.conservation.arteries.residual_m3 == pytest.approx(
        0, rel=0, abs=VOLUME_TOLERANCE_M3
    )
    assert max(map(abs, result.conservation.junction_residual_m3.values())) < VOLUME_TOLERANCE_M3


def test_adan56_published_comparison_and_refinement_fixture() -> None:
    report = json.loads((SOURCE / 'verification.json').read_text(encoding='utf-8'))
    reference = json.loads((SOURCE / 'fvm-reference.json').read_text(encoding='utf-8'))
    assert reference['source_doi'] == SOURCE_DOI
    assert reference['time_s'] == report['time_s']
    coarse, fine = report['coarse_grid'], report['fine_grid']
    tolerances = {'pressure_pa': 200, 'flow_m3_per_s': 5e-6}
    periodicity = {'pressure_pa': 15, 'flow_m3_per_s': 5e-8}
    for name in PROBES:
        for quantity, tolerance in tolerances.items():
            fine_error = fine['published_errors_si'][name][quantity]['rms']
            assert fine_error <= tolerance
            assert fine_error < coarse['published_errors_si'][name][quantity]['rms']
            assert fine['periodicity_rms_si'][name][quantity] <= periodicity[quantity]
            assert len(report['fine_grid_probes_si'][name][quantity]) == len(reference['time_s'])


def test_comparison_rejects_incompatible_controlled_inputs() -> None:
    recipes = read_document(_Recipes, SOURCE / 'recipes.json')
    baseline = CaseInput.model_validate(_recipe_case(recipes.order_comparison.fine))
    coarser = CaseInput.model_validate(_recipe_case(recipes.order_comparison.coarse))
    validate_controls(baseline, coarser, spatial=True)
    with pytest.raises(ValueError, match='controlled mesh'):
        validate_controls(baseline, coarser)

    changed = coarser.model_copy(deep=True)
    next(iter(changed.probes.values())).position_m += 0.001
    with pytest.raises(ValueError, match='probes'):
        validate_controls(baseline, changed, spatial=True)


def test_comparison_rejects_bad_result_metadata() -> None:
    case = load_case(EXAMPLE)
    result = record_case(replace(case, end_time=0.001), sample_intervals=2)
    document = read_document(CaseInput, EXAMPLE)
    validate_run(result, document, 0, 0.001, 2)
    with pytest.raises(ValueError, match='sample grid'):
        validate_run(result, document, 0, 0.002, 2)
    with pytest.raises(ValueError, match='sample grid'):
        validate_run(result, document, 0, 0.001, 3)
    next(iter(result.probes.values())).position_m += 0.001
    with pytest.raises(ValueError, match='probe locations'):
        validate_run(result, document, 0, 0.001, 2)


@pytest.mark.parametrize('time', [-0.001, 1.001])
def test_comparison_rejects_out_of_range_samples(time: float) -> None:
    with pytest.raises(ValueError, match='outside'):
        _linear([0.0, 1.0], [1.0, 0.0], time)


def test_comparison_rejects_result_without_matching_receipt(tmp_path: Path) -> None:
    result = tmp_path / 'coarse-results.json'
    write_json(result, {})
    with pytest.raises(ValueError, match='no manifest'):
        compare_files((result,))
    recipes = read_document(_Recipes, SOURCE / 'recipes.json')
    write_json(
        result.with_suffix('.manifest.json'),
        {
            'schema_version': 1,
            'case': _recipe_case(recipes.verification.coarse),
            'sample_intervals': recipes.verification.coarse.sample_intervals,
            'provenance': {},
            'result_sha256': 'a' * 64,
        },
    )
    with pytest.raises(ValueError, match='checksum'):
        compare_files((result,))

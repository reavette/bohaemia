"""Check that the ventricular inlet can drive the full ADAN56 network."""

import json
from concurrent.futures import ThreadPoolExecutor
from typing import TYPE_CHECKING

import pytest

from bohaemia.boundary_conditions import VentricularInlet
from bohaemia.case import load_case
from tools.adan56_benchmark import case_document
from tools.adan56_cardiac import (
    Recipe,
    _checkpoint,
    _record,
    _restore,
    _validate,
    _write,
    make_case,
)
from tools.cardiac_benchmark import ASSETS, ROOT, read_inputs

if TYPE_CHECKING:
    from pathlib import Path


def test_parallel_cardiac_study_starts_preserve_one_manifest(tmp_path: Path) -> None:
    manifest = tmp_path / 'manifest.json'
    candidates = [{'recipe': 'first'}, {'recipe': 'second'}]
    with ThreadPoolExecutor(max_workers=len(candidates)) as pool:
        writes = [
            pool.submit(_write, manifest, candidate, create_only=True) for candidate in candidates
        ]
        for write in writes:
            write.result()

    saved = json.loads(manifest.read_text())
    assert saved in candidates
    _write(manifest, {'recipe': 'third'}, create_only=True)
    assert json.loads(manifest.read_text()) == saved
    assert list(tmp_path.iterdir()) == [manifest]


@pytest.mark.parametrize('name', ['normal', 'reduced_contractility'])
def test_cardiac_inlet_on_adan56(tmp_path: Path, name: str) -> None:
    recipe = Recipe.model_validate_json((ASSETS / 'adan56/cardiac-study.json').read_bytes())
    settings = read_inputs()
    path = tmp_path / 'network.json'
    document = case_document(
        maximum_cell_width_m=recipe.maximum_cell_width_m,
        cfl=recipe.cfl,
        duration_s=0.008,
        accuracy_order=recipe.accuracy_order,
    )
    path.write_text(json.dumps(document))
    base = load_case(path)
    coupled = make_case(settings, name, recipe, base)
    tube = make_case(settings, name, recipe, None)

    expected_segment_count = 77
    assert len(coupled.solver.vessels) == expected_segment_count
    assert set(coupled.probes) == set(base.probes)
    assert coupled.initial.capacitor_pressures == base.initial.capacitor_pressures
    assert coupled.solver.vessels['aortic_arch_I'].inlet == ROOT
    network_inlet, tube_inlet = (case.solver.nodes[ROOT] for case in (coupled, tube))
    assert isinstance(network_inlet, VentricularInlet)
    assert isinstance(tube_inlet, VentricularInlet)
    assert network_inlet.ventricle == tube_inlet.ventricle
    assert network_inlet.aortic_valve == tube_inlet.aortic_valve
    assert network_inlet.atrial_pressure(0) == tube_inlet.atrial_pressure(0)

    result, middle = _record(coupled, coupled.initial, 0.004, 2)
    _validate(result, recipe)
    checkpoint = _restore(json.loads(json.dumps(_checkpoint(middle))))
    assert checkpoint == middle
    resumed, final = _record(coupled, checkpoint, 0.008, 2)
    _validate(resumed, recipe)
    assert resumed.time_s == [0.004, 0.006, 0.008]
    assert final.time == base.end_time
    assert resumed.ventricles[ROOT].samples[-1].aortic_root_pressure_pa is not None

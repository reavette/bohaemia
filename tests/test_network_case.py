import json
import sys
from pathlib import Path
from typing import TYPE_CHECKING

import pytest

from bohaemia.boundary_conditions import NetworkInlet
from bohaemia.case import CaseFormatError, Probe, load_case
from bohaemia.case.__main__ import main
from bohaemia.discretisation import TaperedElasticFiniteVolume
from bohaemia.discretisation._quadratic import THIRD_ORDER
from bohaemia.vessel import VesselState
from tools.cardiac_benchmark import make_benchmark, read_inputs

if TYPE_CHECKING:
    from collections.abc import Sequence

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'


def test_prescribed_case_runs_with_taper_and_junction() -> None:
    case = load_case(EXAMPLES / 'prescribed-flow.json')
    assert case.solver.accuracy_order == THIRD_ORDER
    assert case.probes == {
        'inlet': Probe('proximal', 0),
        'distal_midpoint': Probe('distal', 0.06),
    }
    proximal = case.solver.vessels['proximal']
    assert isinstance(proximal.operator, TaperedElasticFiniteVolume)
    assert proximal.friction is not None
    assert proximal.friction.dynamic_viscosity == pytest.approx(0.004)
    for wall, state in zip(
        proximal.operator.cell_walls, case.initial.states['proximal'], strict=True
    ):
        assert wall.pressure(state.area) == pytest.approx(10000, abs=0.05)
        assert wall.gamma == pytest.approx(0.2)

    inlet = case.solver.nodes['inflow']
    assert isinstance(inlet, NetworkInlet)
    assert inlet.flow(0.01) == pytest.approx(0.0000125)
    assert inlet.flow(0.02) == pytest.approx(0.000025)
    assert inlet.flow(0.15) == 0

    snapshots = list(case.solve())
    assert snapshots[0] == case.initial
    assert snapshots[-1].time == pytest.approx(0.12)
    assert any(state.flow > 0 for snapshot in snapshots for state in snapshot.states['distal'])


def test_ventricular_case_reproduces_reference_trajectory() -> None:
    case = load_case(EXAMPLES / 'ventricular-inlet.json')
    model = make_benchmark(
        read_inputs(), 'normal', case.solver.cfl, accuracy_order=case.solver.accuracy_order
    )
    expected = model.solve(model.initial_state, model.period)
    for actual, reference in zip(case.solve(), expected, strict=True):
        assert actual.time == pytest.approx(reference.time, abs=1e-12, rel=0)
        a, b = actual.ventricular_states['root'], reference.ventricular_states['root']
        assert a.volume == pytest.approx(b.volume, abs=1e-13, rel=0)
        assert a.mitral.flow == pytest.approx(b.mitral.flow, abs=1e-13, rel=0)
        assert a.aortic.flow == pytest.approx(b.aortic.flow, abs=1e-13, rel=0)
        assert a.mitral.opening == pytest.approx(b.mitral.opening, abs=1e-10, rel=0)
        assert a.aortic.opening == pytest.approx(b.aortic.opening, abs=1e-10, rel=0)
        assert actual.capacitor_pressures == pytest.approx(
            reference.capacitor_pressures, abs=1e-7, rel=0
        )


def test_case_keeps_explicit_cells_and_start_time(tmp_path: Path) -> None:
    document = json.loads((EXAMPLES / 'prescribed-flow.json').read_text(encoding='utf-8'))
    start_time = 0.03
    document['simulation']['start_time_s'] = start_time
    document['simulation']['accuracy_order'] = 1
    document['vessels']['distal']['cells'] = 2
    document['vessels']['distal']['initial'] = [
        {'area_m2': 0.00046, 'flow_m3_per_s': -1e-5},
        {'area_m2': 0.00047, 'flow_m3_per_s': 1e-5},
    ]
    path = tmp_path / 'case.json'
    path.write_text(json.dumps(document), encoding='utf-8')
    case = load_case(path)
    initial = next(case.solve())
    assert initial.time == start_time
    assert initial.states['distal'] == (VesselState(0.00046, -1e-5), VesselState(0.00047, 1e-5))


@pytest.mark.parametrize('order', [True, 3.0, '3', 2])
def test_case_rejects_invalid_accuracy_order(tmp_path: Path, order: object) -> None:
    document = json.loads((EXAMPLES / 'prescribed-flow.json').read_text(encoding='utf-8'))
    document['simulation']['accuracy_order'] = order
    path = tmp_path / 'case.json'
    path.write_text(json.dumps(document), encoding='utf-8')
    with pytest.raises(CaseFormatError, match=r'simulation\.accuracy_order'):
        load_case(path)


def test_schema_command_prints_versioned_contract(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(sys, 'argv', ['bohaemia.case', '--schema'])
    main()
    schema = json.loads(capsys.readouterr().out)
    assert schema['properties']['schema_version']['const'] == 1
    vessel = schema['$defs']['VesselInput']
    assert vessel['additionalProperties'] is False
    assert 'outlet_wall' not in vessel['required']
    assert vessel['properties']['outlet_wall']['$ref'] == '#/$defs/WallInput'


@pytest.mark.parametrize(
    ('keys', 'value', 'message'),
    [
        (('schema_version',), 2, r'\$\.schema_version: unsupported case version'),
        (('schema_version',), True, r'\$\.schema_version: expected an integer'),
        (('density_kg_per_m3',), float('inf'), r'\$\.density_kg_per_m3: .*finite number'),
        (('density_kg_per_m3',), '1060', r'\$\.density_kg_per_m3: .*valid number'),
        (('vessels', 'proximal', 'cells'), True, r'\.cells: .*valid integer'),
        (('vessels', 'proximal', 'friction'), None, 'omit this field'),
        (('vessels', 'distal', 'outlet_wall'), None, 'omit this field'),
        (('simulation', 'cfl'), 2, 'cfl must be at most 1'),
        (('nodes', 'inflow', 'flow_m3_per_s'), [[0, 0], [0, 1]], r'flow_m3_per_s.*signal times'),
        (('nodes', 'inflow', 'kind'), 'unknown', r'\$\.nodes\.inflow: .*expected tags'),
        (('vessels', 'proximal', 'outlet'), 'missing', "refers to unknown node 'missing'"),
        (('vessels', 'proximal', 'wall', 'gamma_pa_s_per_m'), -1, 'gamma must be non-negative'),
        (('vessels', 'proximal', 'initial'), [], 'expected one initial state per grid cell'),
        (('probes', 'inlet', 'position_m'), 1, r'position_m: position must lie on vessel'),
        (('extra',), 0, r'\$\.extra: Extra inputs are not permitted'),
    ],
)
def test_rejects_invalid_case_fields(
    tmp_path: Path, keys: Sequence[str], value: object, message: str
) -> None:
    document = json.loads((EXAMPLES / 'prescribed-flow.json').read_text(encoding='utf-8'))
    parent = document
    for key in keys[:-1]:
        parent = parent[key]
    parent[keys[-1]] = value
    path = tmp_path / 'case.json'
    path.write_text(json.dumps(document), encoding='utf-8')
    with pytest.raises(CaseFormatError, match=message):
        load_case(path)


@pytest.mark.parametrize(
    ('document', 'message'),
    [('{', 'Expecting property name'), ('{"a": 1, "a": 2}', "duplicate JSON key 'a'")],
)
def test_rejects_invalid_json(tmp_path: Path, document: str, message: str) -> None:
    path = tmp_path / 'bad.json'
    path.write_text(document, encoding='utf-8')
    with pytest.raises(CaseFormatError, match=message):
        load_case(path)

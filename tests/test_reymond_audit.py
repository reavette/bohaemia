import json
import sys
from typing import TYPE_CHECKING

import pytest

from tools.reymond_audit import audit_case, main
from tools.reymond_benchmark import PERIOD, case_document

if TYPE_CHECKING:
    from pathlib import Path


@pytest.fixture
def coupled_case() -> dict:
    return case_document(duration=PERIOD, maximum_cell_width=0.03, cfl=0.35, wall_memory=True)


def test_audit_distinguishes_printed_inputs_from_reconstruction(coupled_case: dict) -> None:
    report = audit_case(coupled_case)
    printed_segment_count = 103
    printed_terminal_count = 47
    out_of_range_count = 19
    m2_segment = 71
    simple_junction_count = 48
    assert report['case_matches_checked_inputs']
    assert report['compared_segments'] == printed_segment_count
    assert report['compared_terminal_beds'] == printed_terminal_count
    assert report['unresolved_for_exact_reproduction']
    terminals = report['terminal_impedance']
    assert (
        sum(not row['eq14_fraction_within_reported_range'] for row in terminals)
        == out_of_range_count
    )
    m2 = next(row for row in terminals if row['segment'] == m2_segment)
    assert m2['eq14_distal_resistance_pa_s_per_m3'] < 0
    assert m2['case_distal_resistance_pa_s_per_m3'] > 0
    assert not m2['case_proximal_matches_eq14']
    junctions = report['junction_reflection_at_reference_pressure']
    assert len(junctions) == simple_junction_count
    assert {row['node'] for row in junctions if not row['within_reported_limit']} == {
        'join-3',
        'join-28',
        'join-35',
    }


def test_audit_detects_a_changed_case_and_reports_it(
    coupled_case: dict, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source = tmp_path / 'case.json'
    output = tmp_path / 'audit.json'
    coupled_case['vessels']['27']['outlet_wall']['reference_area_m2'] *= 1.01
    terminal = coupled_case['nodes']['outlet-71']
    terminal['proximal_resistance_pa_s_per_m3'] *= 0.5
    terminal['distal_resistance_pa_s_per_m3'] *= 0.5
    source.write_text(json.dumps(coupled_case))
    monkeypatch.setattr(
        sys, 'argv', ['reymond_audit', '--case', str(source), '--output', str(output)]
    )
    with pytest.raises(SystemExit) as error:
        main()
    assert error.value.code == 1
    report = json.loads(output.read_text())
    assert not report['case_matches_checked_inputs']
    assert {row['field'] for row in report['differences']} == {
        'vessels.27.outlet_wall.reference_area_m2',
        'nodes.outlet-71.total_resistance_pa_s_per_m3',
    }

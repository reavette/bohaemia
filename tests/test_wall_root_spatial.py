from collections import deque
from dataclasses import replace
from math import fsum

import pytest

from bohaemia.case import load_case
from bohaemia.vessel import VesselState
from tools._wall_root_spatial import ROOT_PRESSURE, decompose, record, restrict
from tools.wall_viscosity_benchmark import EXAMPLE, WINDOW, _coupled_case


def test_restriction_preserves_cell_integrals_and_lumped_states() -> None:
    base = load_case(EXAMPLE).initial
    fine = tuple(VesselState(2 + i, -5 + 2 * i) for i in range(8))
    snapshot = replace(base, time=WINDOW[0], states={'aorta': fine})
    coarse = restrict(snapshot, 4)

    assert coarse.states['aorta'] == tuple(VesselState(2.5 + 2 * i, -4 + 4 * i) for i in range(4))
    for field in ('area', 'flow'):
        assert fsum(getattr(s, field) for s in fine) / len(fine) == (
            fsum(getattr(s, field) for s in coarse.states['aorta']) / 4
        )
    assert coarse.time == snapshot.time
    assert coarse.ventricular_states == snapshot.ventricular_states
    assert coarse.capacitor_pressures == snapshot.capacitor_pressures
    with pytest.raises(ValueError, match='nested meshes'):
        restrict(snapshot, 3)


def test_pressure_decomposition_keeps_signs_and_common_sample_times() -> None:
    coarse = {'time_s': [0, 1], 'traces_si': {ROOT_PRESSURE: [11, 17]}}
    projected = {'time_s': [0, 1], 'traces_si': {ROOT_PRESSURE: [13, 15]}}
    fine = {'time_s': [0, 1], 'traces_si': {ROOT_PRESSURE: [12, 16]}}
    out = decompose(coarse, projected, fine)[ROOT_PRESSURE]
    assert out['signed_pa'] == {'evolution': [-2, 2], 'recovery': [1, -1], 'total': [-1, 1]}
    assert out['rms_pa'] == {'evolution': 2, 'recovery': 1, 'total': 1}
    with pytest.raises(ValueError, match='identical phase clocks'):
        decompose(coarse, projected, {**fine, 'time_s': [0, 1.01]})


def test_viscous_pressures_share_the_accepted_phase_clock() -> None:
    base = load_case(EXAMPLE)
    early = _coupled_case(base, 8, 0.4)
    start = deque(early.solve(), maxlen=1)[0]
    case = replace(early, initial=start, end_time=WINDOW[1])
    run, phases = record(case)
    assert run['time_s'] == [state.time for state in phases]
    assert (phases[0].time, phases[-1].time) == WINDOW
    assert set(run['pressure_components']) == {'root', 'near_2mm', 'near_8mm', 'midpoint'}
    assert not any(run['pressure_components']['root']['viscous_pa'])
    assert any(run['pressure_components']['near_2mm']['viscous_pa'])
    for name, fields in run['pressure_components'].items():
        assert run['traces_si'][f'{name}_pressure_pa'] == [
            a + b for a, b in zip(fields['elastic_pa'], fields['viscous_pa'], strict=True)
        ]

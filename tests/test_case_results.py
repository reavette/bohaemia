import sys
from bisect import bisect_right
from dataclasses import replace
from itertools import pairwise
from math import pi
from pathlib import Path
from typing import TYPE_CHECKING, Literal

import pytest

from bohaemia.boundary_conditions import NetworkInlet, VentricularInlet, WindkesselOutlet
from bohaemia.case import NetworkCase, Probe, load_case
from bohaemia.case.__main__ import main
from bohaemia.case.results import CaseResult, record_case
from bohaemia.discretisation import ElasticFiniteVolume, TaperedElasticFiniteVolume, UniformGrid
from bohaemia.heart import IdealValve
from bohaemia.heart.reymond import ReymondVentricle
from bohaemia.network import ElasticNetworkSolver, NetworkSnapshot, NetworkVessel
from bohaemia.vessel import SquareRootWallLaw, VesselEnd, VesselState

if TYPE_CHECKING:
    from bohaemia.network import NetworkStep

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'


def test_probe_clock_and_viscoelastic_pressure_use_the_accepted_steps() -> None:
    case = load_case(EXAMPLES / 'prescribed-flow.json')
    case = replace(case, solver=replace(case.solver, accuracy_order=1))
    operator = case.solver.vessels['proximal'].operator
    assert isinstance(operator, TaperedElasticFiniteVolume)
    index = 11
    position = operator.grid.face_positions[index]
    case = replace(case, probes={**case.probes, 'proximal_interior': Probe('proximal', position)})
    steps: list[NetworkStep] = []
    snapshots = list(case.solve(on_step=steps.append))
    assert snapshots == list(case.solve())
    intervals = 41
    result = record_case(case, sample_intervals=intervals)
    assert result.accepted_steps == len(steps)
    assert result.time_s == pytest.approx(
        [case.end_time * i / intervals for i in range(intervals + 1)]
    )
    assert len({round(b.time - a.time, 9) for a, b in pairwise(snapshots)}) > 1
    assert any(time not in {s.time for s in snapshots} for time in result.time_s[1:-1])

    wall = operator.cell_walls[index]
    starts = [step.before.time for step in steps]
    for i, time in enumerate(result.time_s):
        step = steps[bisect_right(starts, time) - 1]
        dt = step.after.time - step.before.time
        old = step.before.states['proximal'][index]
        new = step.after.states['proximal'][index]
        area_rate = (new.area - old.area) / dt
        area = old.area + (time - step.before.time) * area_rate
        probe = result.probes['proximal_interior'].samples[i]
        assert probe.area_m2 == pytest.approx(area, abs=1e-15, rel=0)
        assert probe.pressure_pa == pytest.approx(
            wall.pressure(area) + wall.viscous_pressure(area, area_rate=area_rate),
            abs=1e-8,
            rel=0,
        )
        assert pi * (probe.diameter_m / 2) ** 2 == pytest.approx(probe.area_m2, abs=1e-15, rel=0)
        assert probe.velocity_m_per_s * probe.area_m2 == pytest.approx(
            probe.flow_m3_per_s,
            abs=1e-17,
            rel=0,
        )
        inflow = result.probes['inlet'].samples[i]
        assert inflow.flow_m3_per_s == step.boundary_fluxes['proximal'].inlet.area

    balances = result.conservation
    assert balances.arteries.inflow_m3 > 0
    for balance in [balances.arteries, *balances.vessels.values()]:
        assert balance.residual_m3 == pytest.approx(0, abs=1e-15, rel=0)
    assert balances.junction_residual_m3['join'] == pytest.approx(0, abs=1e-15, rel=0)
    assert balances.network == balances.arteries


def test_cardiac_and_outlet_samples_share_root_flux_and_clock() -> None:
    case = load_case(EXAMPLES / 'ventricular-inlet.json')
    case = replace(case, solver=replace(case.solver, accuracy_order=1))
    result = record_case(case, sample_intervals=89)
    root, outlet = case.solver.nodes['root'], case.solver.nodes['outlet']
    assert isinstance(root, VentricularInlet)
    assert isinstance(outlet, WindkesselOutlet)
    heart = result.ventricles['root']
    assert heart.vessel == 'aorta'
    steps: list[NetworkStep] = []
    final = list(case.solve(on_step=steps.append))[-1]
    starts = [step.before.time for step in steps]
    for time, lv, probe, wk in zip(
        result.time_s,
        heart.samples,
        result.probes['root'].samples,
        result.windkessels['outlet'],
        strict=True,
    ):
        step = steps[bisect_right(starts, time) - 1]
        accepted = step.boundary_states['aorta', VesselEnd.INLET].state
        assert lv.aortic_flow_m3_per_s == accepted.flow == probe.flow_m3_per_s
        assert lv.aortic_root_pressure_pa == probe.pressure_pa
        assert lv.aortic_root_velocity_m_per_s == probe.velocity_m_per_s
        assert lv.pressure_pa == root.ventricle.pressure(time, lv.volume_m3)
        assert wk.inflow_m3_per_s == step.boundary_fluxes['aorta'].outlet.area
        assert (
            wk.distal_flow_m3_per_s
            == (wk.capacitor_pressure_pa - outlet.distal_pressure) / outlet.distal_resistance
        )

    assert (
        result.windkessels['outlet'][-1].capacitor_pressure_pa
        == final.capacitor_pressures['outlet']
    )
    ventricular_balance = result.conservation.ventricles['root']
    assert ventricular_balance.outflow_m3 == result.conservation.arteries.inflow_m3
    assert ventricular_balance.residual_m3 == pytest.approx(0, abs=1e-15, rel=0)
    for events in (heart.aortic_events, heart.mitral_events):
        (opening,) = events.opening_s
        (closing,) = events.closing_s
        assert 0 < opening < closing < case.end_time
        assert opening not in result.time_s


def test_zero_duration_reports_initial_state_without_fabricating_boundary_fluxes() -> None:
    case = load_case(EXAMPLES / 'ventricular-inlet.json')
    result = record_case(replace(case, end_time=case.initial.time))
    assert result.time_s == [case.initial.time]
    assert result.accepted_steps == 0
    assert result.ventricles['root'].samples[0].aortic_root_pressure_pa is None
    assert result.windkessels['outlet'][0].inflow_m3_per_s is None
    assert result.conservation.arteries.residual_m3 == 0


@pytest.mark.parametrize('order', [1, 3])
@pytest.mark.parametrize('ventricular', [False, True])
def test_windkessel_and_network_volume_budgets(order: Literal[1, 3], *, ventricular: bool) -> None:
    if ventricular:
        case = load_case(EXAMPLES / 'ventricular-inlet.json')
        case = replace(case, solver=replace(case.solver, accuracy_order=order))
    else:
        wall = SquareRootWallLaw(1e-4, 10_000, 4, 1040)
        grid = UniformGrid(0.12, 5)
        solver = ElasticNetworkSolver(
            {'tube': NetworkVessel(ElasticFiniteVolume(grid, wall), 'in', 'outlet')},
            {
                'in': NetworkInlet(lambda _: 5e-6),
                'outlet': WindkesselOutlet(1e7, 1e8, 1e-9, 9000),
            },
            accuracy_order=order,
        )
        cells = {'tube': (VesselState(wall.reference_area, 0),) * grid.cell_count}
        case = NetworkCase(solver, NetworkSnapshot(0, cells, {'outlet': 10_000}), 0.04, {})

    result = record_case(case, sample_intervals=13)
    report = result.conservation
    load = case.solver.nodes['outlet']
    assert isinstance(load, WindkesselOutlet)
    capacitor = report.windkessels['outlet']
    assert capacitor.outflow_m3 > 0
    assert capacitor.inflow_m3 == report.arteries.outflow_m3
    pressure_change = (
        result.windkessels['outlet'][-1].capacitor_pressure_pa
        - case.initial.capacitor_pressures['outlet']
    )
    assert capacitor.storage_change_m3 == pytest.approx(load.compliance * pressure_change)
    assert capacitor.residual_m3 == pytest.approx(0, abs=1e-15)
    assert report.network is not None
    upstream = report.ventricles['root'] if ventricular else report.arteries
    assert report.network.inflow_m3 == upstream.inflow_m3
    assert report.network.outflow_m3 == capacitor.outflow_m3
    assert report.network.residual_m3 == pytest.approx(0, abs=1e-15)


def test_older_results_without_compliance_budgets_remain_readable() -> None:
    case = load_case(EXAMPLES / 'ventricular-inlet.json')
    result = record_case(replace(case, end_time=case.initial.time))
    payload = result.model_dump()
    del payload['conservation']['windkessels']
    del payload['conservation']['network']
    restored = CaseResult.model_validate(payload)
    assert restored.conservation.network is None
    assert restored.conservation.windkessels == {}


def test_case_cli_writes_a_versioned_report(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    output = tmp_path / 'result.json'
    monkeypatch.setattr(
        sys,
        'argv',
        [
            'bohaemia.case',
            str(EXAMPLES / 'prescribed-flow.json'),
            '--output',
            str(output),
            '--sample-intervals',
            '4',
        ],
    )
    main()
    record = CaseResult.model_validate_json(output.read_bytes())
    assert record.schema_version == 1
    assert record.time_s == pytest.approx([0, 0.03, 0.06, 0.09, 0.12])


def test_first_order_windkessel_samples_follow_exact_step_response() -> None:
    case = load_case(EXAMPLES / 'ventricular-inlet.json')
    load = WindkesselOutlet(5e6, 1e8, 5e-13, 0)
    solver = replace(case.solver, accuracy_order=1, nodes={**case.solver.nodes, 'outlet': load})
    result = record_case(replace(case, solver=solver, end_time=0.0002), sample_intervals=2)
    initial, middle, _ = result.windkessels['outlet']
    assert result.accepted_steps == 1
    assert initial.inflow_m3_per_s is not None
    expected = load.advance_pressure(
        capacitor_pressure=initial.capacitor_pressure_pa,
        flow=initial.inflow_m3_per_s,
        timestep=result.time_s[1],
    )
    assert middle.capacitor_pressure_pa == pytest.approx(expected)


def test_reymond_python_api_reports_its_integrated_filling_law() -> None:
    case = load_case(EXAMPLES / 'ventricular-inlet.json')
    heart = ReymondVentricle(lambda _: 5e6, 1e-5, 1500, 1e8, 500)
    inlet = VentricularInlet(heart, IdealValve(1e8), None, lambda _: 0)
    solver = replace(case.solver, nodes={**case.solver.nodes, 'root': inlet})
    result = record_case(replace(case, solver=solver, end_time=0.0002), sample_intervals=2)
    for time, sample in zip(result.time_s, result.ventricles['root'].samples, strict=True):
        assert sample.mitral_flow_m3_per_s == pytest.approx(
            heart.filling_flow(time, sample.volume_m3)
        )
    assert result.conservation.ventricles['root'].inflow_m3 > 0

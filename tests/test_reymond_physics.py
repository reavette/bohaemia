"""Checks for the constitutive and harmonic terms of the Reymond model."""

import csv
import json
from dataclasses import replace
from math import exp, fsum, log, pi
from pathlib import Path
from typing import TYPE_CHECKING

import pytest

from bohaemia.boundary_conditions.junctions import JunctionEndpoint, lossless_junction_states
from bohaemia.boundary_conditions.windkessel import WindkesselOutlet
from bohaemia.case import load_case
from bohaemia.case.results import record_case, record_case_with_state
from bohaemia.discretisation import BoundaryFluxes, ElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._quadratic import QuadraticFiniteVolume
from bohaemia.heart.reymond import CoronaryModulation, ReymondVentricle
from bohaemia.vessel import FluidFriction, SquareRootWallLaw, VesselEnd, VesselState
from bohaemia.vessel.reymond import RELAXATION_SPECTRUM, HolensteinHistory, ReymondWall
from bohaemia.vessel.wall import ReymondElasticWallLaw
from bohaemia.vessel.womersley import WomersleyMode, periodic_wall_forcing
from tools import reymond_study
from tools.reymond_benchmark import PROBES, case_document, elastance_knots, read_topology
from tools.reymond_data import TERMINALS, read_segments
from tools.reymond_inflow import _cut_case, _published_knots
from tools.reymond_study import (
    CompletedBeat,
    Study,
    _beat,
    _capture,
    _checkpoint,
    _coronary_case,
    _forcing,
    _parabolic_forcing,
    _restore,
    _Station,
)

if TYPE_CHECKING:
    from bohaemia.case import NetworkCase

TABLE = Path(__file__).parents[1] / 'assets' / 'reymond' / 'vessels.csv'


def test_reymond_table_contains_all_segments_and_terminal_loads() -> None:
    with TABLE.open() as source:
        data = list(csv.DictReader(source))
    assert [int(row['segment_id']) for row in data] == list(range(1, 104))
    terminals = [row for row in data if row['terminal_resistance_mmhg_s_per_ml']]
    expected_terminal_count = 47
    assert len(terminals) == expected_terminal_count
    assert all(float(row['terminal_compliance_x1e5_ml_per_mmhg']) > 0 for row in terminals)


def test_all_reymond_outlets_preserve_total_resistance() -> None:
    for segment in read_segments().values():
        outlet = segment.outlet()
        if outlet is not None:
            assert outlet.proximal_resistance + outlet.distal_resistance == pytest.approx(
                segment.terminal_resistance
            )
            assert outlet.compliance == segment.terminal_compliance


def test_prescribed_reymond_inflow_preserves_the_downstream_network(tmp_path: Path) -> None:
    original = case_document(duration=1e-5, maximum_cell_width=0.03, cfl=0.35, wall_memory=True)
    knots = _published_knots()
    cut = _cut_case(original, knots)
    vessels = original['vessels']
    assert isinstance(vessels, dict)
    assert vessels.keys() - cut['vessels'].keys() == {'1', '96', '97', '98', '99'}
    for name, vessel in cut['vessels'].items():
        assert vessel == vessels[name]
    path = tmp_path / 'prescribed-reymond.json'
    path.write_text(json.dumps(cut))
    result = record_case(load_case(path), sample_intervals=2)
    balance = result.conservation.network
    assert balance is not None
    assert balance.inflow_m3 == pytest.approx(knots[0][1] * 1e-5, abs=1e-15)
    assert balance.residual_m3 == pytest.approx(0, abs=1e-15)


@pytest.mark.parametrize('wall_memory', [False, True])
def test_reymond_figure_2_network_runs_through_case(tmp_path: Path, *, wall_memory: bool) -> None:
    segments = read_segments()
    topology = read_topology(segments)
    assert topology[6].outlet == topology[20].outlet == topology[56].inlet
    assert topology[66].inlet == topology[62].inlet == topology[79].outlet
    assert topology[77].outlet == topology[69].outlet == topology[78].inlet
    assert topology[1].outlet == topology[95].inlet == topology[97].inlet
    assert topology[68].external_pressure == pytest.approx(15 * 133.322)
    document = case_document(
        duration=1e-5, maximum_cell_width=0.03, cfl=0.35, wall_memory=wall_memory
    )
    path = tmp_path / 'reymond.json'
    path.write_text(json.dumps(document))
    case = load_case(path)
    result = record_case(case, sample_intervals=2)
    assert result.probes.keys() == PROBES.keys()
    assert len(result.windkessels) == TERMINALS
    assert result.conservation.network is not None
    assert result.conservation.network.residual_m3 == pytest.approx(0, abs=1e-15)


def test_wall_memory_remains_continuous_across_a_checkpoint(tmp_path: Path) -> None:
    example = TABLE.parents[2] / 'examples' / 'ventricular-inlet.json'
    document = json.loads(example.read_text())
    document['simulation']['end_time_s'] = 0.006
    vessel = document['vessels']['aorta']
    vessel['wall'] = {
        'kind': 'reymond_viscoelastic',
        'reference_area_m2': vessel['wall']['reference_area_m2'],
        'reference_pressure_pa': 10000,
        'reference_distensibility_per_pa': 5.46e-3 / 133.322,
        'creep_coefficient': 0.05,
    }
    path = tmp_path / 'memory.json'
    path.write_text(json.dumps(document))
    case = load_case(path)
    checkpoint_time = 0.003
    frames = list(case.solve(time_stops=(checkpoint_time,)))
    middle = next(frame for frame in frames if frame.time == checkpoint_time)
    assert middle.wall_histories['aorta'] != frames[0].wall_histories['aorta']
    resumed = list(
        case.solver.solve(
            middle.states,
            end_time=case.end_time,
            start_time=middle.time,
            initial_ventricular_states=middle.ventricular_states,
            initial_capacitor_pressures=middle.capacitor_pressures,
            initial_wall_histories=middle.wall_histories,
        )
    )
    assert resumed == frames[frames.index(middle) :]


def test_reymond_pulsatile_forcing_and_coronary_volume_at_restart(tmp_path: Path) -> None:
    start = 1e-5
    case_path = tmp_path / 'reymond.json'
    case_path.write_text(
        json.dumps(
            case_document(duration=start, maximum_cell_width=0.03, cfl=0.35, wall_memory=True)
        )
    )
    case = _coronary_case(load_case(case_path), 0.25)
    study = Study.model_validate(
        {
            'maximum_cell_widths_m': [0.03],
            'cfl': 0.35,
            'coronary_fractions': [0.25],
            'phase_intervals': 8,
            'harmonics': 1,
            'maximum_beats': 3,
            'periodicity_tolerance': 0.01,
        }
    )
    profiles = []
    _, checkpoint = record_case_with_state(
        case,
        sample_intervals=study.phase_intervals,
        on_phase=lambda frame: _capture(case.solver, profiles, start, frame),
    )
    snapshot = _restore(json.loads(json.dumps(_checkpoint(checkpoint))))
    assert snapshot == checkpoint
    phase = _beat(profiles)
    sample = record_case(case, sample_intervals=2)
    complete = CompletedBeat(
        schema_version=1,
        number=1,
        fingerprint='sample',
        converged=False,
        periodicity=None,
        volume_residual_m3=0,
        result=sample,
        snapshot=_checkpoint(snapshot),
        phase_profiles=phase,
    )
    encoded = complete.model_dump_json()
    assert CompletedBeat.model_validate_json(encoded).model_dump_json() == encoded
    forcing = _forcing(case, phase, study)
    vessels = {
        name: replace(vessel, pulsatile_forcing=forcing[name])
        for name, vessel in case.solver.vessels.items()
    }
    solver = replace(case.solver, vessels=vessels)
    restarted = replace(case, initial=snapshot, end_time=2 * start, solver=solver)
    result = record_case(restarted, sample_intervals=2)
    assert result.conservation.network is not None
    assert result.conservation.network.residual_m3 == pytest.approx(0, abs=1e-15)
    outlet = 'outlet-98'
    reference = case.solver.nodes[outlet]
    assert isinstance(reference, WindkesselOutlet)
    pressure = snapshot.capacitor_pressures[outlet]
    effective, scaled_pressure = solver.windkessel_state(outlet, pressure, 0.34)
    assert effective.compliance < reference.compliance
    assert (scaled_pressure - effective.distal_pressure) * effective.compliance == pytest.approx(
        (pressure - reference.distal_pressure) * reference.compliance, abs=1e-15
    )


def test_reymond_elastance_uses_published_timing_and_extrema() -> None:
    knots = elastance_knots()
    scale = 133.322 / 1e-6
    assert knots[0] == pytest.approx((0, 0.08 * scale))
    assert knots[-1] == pytest.approx((0.8, 0.08 * scale))
    assert max(knots, key=lambda row: row[1]) == pytest.approx((0.34, 2.6 * scale))


@pytest.mark.parametrize('pressure', [5500, 9000, 13332.2, 16000, 24000])
def test_reymond_pressure_inverts_area_including_memory(pressure: float) -> None:
    wall = ReymondWall(8e-4, 13332.2, 5.46e-3 / 133.322, 1050, 0.05)
    area = wall.elastic_area(pressure)
    start = HolensteinHistory.equilibrium(wall.reference_area)
    history = start.advance_constant(area, 0.02)
    assert wall.pressure(area + wall.creep_area(history), history) == pytest.approx(pressure)
    derivative = (wall.elastic_area(pressure + 0.1) - wall.elastic_area(pressure - 0.1)) / 0.2
    assert wall.compliance(pressure) == pytest.approx(derivative)


def test_reymond_wall_rejects_nonpositive_elastic_area() -> None:
    wall = ReymondWall(8e-4, 13332.2, 5.46e-3 / 133.322, 1050, 0.05)
    with pytest.raises(ValueError, match='elastic_area'):
        wall.elastic_area(2500)


def test_reymond_control_characteristic_and_flux_match_wall_derivatives() -> None:
    wall = ReymondElasticWallLaw(ReymondWall(8e-4, 13332.2, 5.46e-3 / 133.322, 1050, 0))
    area = wall.area(10000)
    assert wall.area_from_characteristic_integral(
        wall.characteristic_integral(area)
    ) == pytest.approx(area, rel=1e-10)
    step = area * 1e-5
    derivative = (
        wall.pressure_flux_primitive(area + step) - wall.pressure_flux_primitive(area - step)
    ) / (2 * step)
    assert derivative == pytest.approx(wall.wave_speed(area) ** 2, rel=1e-8)


def test_reymond_elastic_control_runs_through_network_case(tmp_path: Path) -> None:
    example = TABLE.parents[2] / 'examples' / 'prescribed-flow.json'
    document = json.loads(example.read_text())
    document['simulation']['end_time_s'] = 0.001
    document['nodes']['join']['kind'] = 'static_pressure_junction'
    for vessel in document['vessels'].values():
        for field in ('wall', 'outlet_wall'):
            if field in vessel:
                wall = vessel[field]
                vessel[field] = {
                    'kind': 'reymond_elastic',
                    'reference_area_m2': wall['reference_area_m2'],
                    'reference_pressure_pa': 10000,
                    'reference_distensibility_per_pa': 5.46e-3 / 133.322,
                }
    path = tmp_path / 'case.json'
    path.write_text(json.dumps(document))
    result = record_case(load_case(path), sample_intervals=2)
    assert result.probes['inlet'].samples[-1].flow_m3_per_s > 0
    assert result.conservation.arteries.residual_m3 == pytest.approx(0, abs=1e-14)


@pytest.mark.parametrize('time', [0.00001, 0.00081, 0.01, 0.1, 0.41, 1.0])
def test_wall_memory_quadrature_resolves_published_kernel(time: float) -> None:
    expected = (exp(-time / 0.41) - exp(-time / 0.00081)) / time
    discrete = fsum(weight * rate * exp(-rate * time) for rate, weight in RELAXATION_SPECTRUM)
    assert discrete == pytest.approx(expected, rel=2e-5)


def test_wall_memory_reproduces_creep_step_and_equilibrates() -> None:
    wall = ReymondWall(8e-4, 13332.2, 5.46e-3 / 133.322, 1050, 0.05)
    area = wall.reference_area
    target = 1.1 * area
    initial = HolensteinHistory.equilibrium(area)
    assert not any(initial.rates(area))
    assert wall.creep_area(initial.advance_constant(target, 0.01)) > 0
    assert wall.creep_area(initial.advance_constant(target, 30)) == pytest.approx(
        0.05 * (target - area) * log(0.41 / 0.00081)
    )


def test_reymond_implicit_memory_stage_satisfies_each_equation() -> None:
    wall = ReymondWall(8e-4, 13332.2, 5.46e-3 / 133.322, 1050, 0.05)
    predictor = HolensteinHistory.equilibrium(7.9e-4).advance_constant(7.7e-4, 0.02)
    diagonal = 0.002
    history, rates = wall.history_stage(wall.reference_area, predictor, diagonal)
    elastic = wall.reference_area - wall.creep_area(history)
    assert history.rates(elastic) == pytest.approx(rates)
    assert history.areas == pytest.approx(
        tuple(value + diagonal * rate for value, rate in zip(predictor.areas, rates, strict=True))
    )


@pytest.mark.parametrize('radius', [0.0005, 0.015])
def test_womersley_mode_integrates_to_prescribed_flow(radius: float) -> None:
    mode = WomersleyMode(radius, 1050, 0.004, 12.5)
    flow = 2.1e-6 + 3.2e-6j
    cells = 3000
    integrated = 0j
    for cell in range(cells):
        fraction = (cell + 0.5) / cells
        integrated += mode.velocity(flow, radius_fraction=fraction) * fraction
    integrated *= 2 * pi * radius**2 / cells
    assert integrated == pytest.approx(flow, rel=1e-6)
    assert mode.velocity(flow, radius_fraction=1) == pytest.approx(0j)


def test_periodic_womersley_mean_is_parabolic() -> None:
    radius, viscosity, flow = 0.002, 0.004, 2e-6
    forcing = periodic_wall_forcing(
        [flow] * 32, period=0.8, radius=radius, density=1050, viscosity=viscosity, harmonics=8
    )
    assert forcing == (forcing[0],) * 32
    area = pi * radius**2
    assert forcing[0].shear_pa == pytest.approx(-4 * viscosity * flow / (area * radius))
    assert forcing[0].momentum_flux_m4_per_s2 == pytest.approx(4 * flow**2 / (3 * area), rel=1e-5)


def test_parabolic_elastic_control_has_the_analytic_momentum_flux(tmp_path: Path) -> None:
    path = tmp_path / 'control.json'
    path.write_text(json.dumps(case_document(duration=1e-5, maximum_cell_width=0.03, cfl=0.35)))
    base = load_case(path)
    area = 1e-4
    flow = 1e-6
    station = _Station((area,) * 4, (flow, -flow, flow, -flow), (1e4,) * 4)
    beat = {
        name: (station,) * (vessel.operator.grid.cell_count + 1)
        for name, vessel in base.solver.vessels.items()
    }
    forcing = _parabolic_forcing(base, beat)
    assert forcing['1'].face_momentum[0] == pytest.approx((flow**2 / (3 * area),) * 4)
    assert forcing['1'].add_current_drag
    assert all(value == 0 for row in forcing['1'].cell_force for value in row)
    case = replace(
        base,
        solver=replace(
            base.solver,
            vessels={
                name: replace(vessel, pulsatile_forcing=forcing[name])
                for name, vessel in base.solver.vessels.items()
            },
        ),
    )
    balance = record_case(case, sample_intervals=2).conservation.network
    assert balance is not None
    assert balance.residual_m3 == pytest.approx(0, abs=1e-15)


@pytest.mark.parametrize('flow_sign', [1, -1])
def test_periodic_shear_keeps_fixed_point_and_opposes_reversal(flow_sign: int) -> None:
    radius, density, viscosity = 0.003, 1050, 0.004
    area = pi * radius**2
    flow = flow_sign * 2e-6
    wall = SquareRootWallLaw(area, 10000, 5, density)
    operator = ElasticFiniteVolume(UniformGrid(0.15, 3), wall)
    quadratic = QuadraticFiniteVolume(operator)
    friction = FluidFriction(viscosity, 2)
    forcing = periodic_wall_forcing(
        [flow] * 32, period=0.8, radius=radius, density=density, viscosity=viscosity, harmonics=4
    )
    old_force = 2 * pi * radius * forcing[0].shear_pa / density
    correction = old_force - friction.momentum_source(VesselState(area, flow), density=density)
    for current in (flow, -flow):
        state = VesselState(area, current)
        flux = operator.physical_flux(state)
        cells = quadratic.reconstruct((state,) * 3)
        rates = quadratic.residual(cells, BoundaryFluxes(flux, flux), friction, (correction,) * 3)
        expected = old_force if current == flow else -old_force
        assert [rate.flow for rate in rates] == pytest.approx([expected] * 3)


def test_static_pressure_junction_matches_pressure_and_flow() -> None:
    def endpoint(area: float, flow: float, end: VesselEnd) -> JunctionEndpoint:
        wall = SquareRootWallLaw(area, 10000, 5.0, 1050)
        operator = ElasticFiniteVolume(UniformGrid(0.15, 4), wall)
        return JunctionEndpoint(end, operator, VesselState(area, flow))

    endpoints = {
        'parent': endpoint(5e-4, 1.2e-4, VesselEnd.OUTLET),
        'branch_a': endpoint(3e-4, 7e-5, VesselEnd.INLET),
        'branch_b': endpoint(2e-4, 3e-5, VesselEnd.INLET),
    }
    solved = lossless_junction_states(endpoints, static_pressure=True)
    pressures = {
        name: endpoints[name].operator.wall.pressure(state.area) for name, state in solved.items()
    }
    assert pressures['branch_a'] == pytest.approx(pressures['parent'])
    assert pressures['branch_b'] == pytest.approx(pressures['parent'])
    assert solved['parent'].flow == pytest.approx(
        solved['branch_a'].flow + solved['branch_b'].flow, abs=1e-13
    )


def test_reymond_chamber_filling_and_ejection_coefficients() -> None:
    ventricle = ReymondVentricle(lambda _: 100e6, 1e-5, 2000, 4e5, 500)
    assert ventricle.filling_flow(0, 2e-5) == pytest.approx(0.0025)
    assert ventricle.filling_flow(0, 4e-5) == 0
    assert ventricle.pressure_drop_coefficients(0, 2e-5) == pytest.approx((1000, 500000))


@pytest.mark.parametrize('coefficient', [0.0, 500.0])
def test_reymond_cardiac_boundary_runs_through_network_case(
    tmp_path: Path, coefficient: float
) -> None:
    example = TABLE.parents[2] / 'examples' / 'ventricular-inlet.json'
    document = json.loads(example.read_text())
    document['simulation']['end_time_s'] = 0.02
    document['nodes']['root'] = {
        'kind': 'reymond_ventricular_inlet',
        'elastance_pa_per_m3': {'period_s': 0.8, 'knots': [[0, 120e6], [0.8, 120e6]]},
        'dead_volume_m3': 15e-6,
        'filling_pressure_pa': 14 * 133.322,
        'filling_resistance_pa_s_per_m3': 0.003 * 133.322 / 1e-6,
        'resistance_coefficient_s_per_m3': coefficient,
        'initial_volume_m3': 110e-6,
    }
    path = tmp_path / 'case.json'
    path.write_text(json.dumps(document))
    result = record_case(load_case(path), sample_intervals=3)
    for sample in result.ventricles['root'].samples:
        assert sample.mitral_flow_m3_per_s == 0
        assert sample.aortic_flow_m3_per_s > 0
        assert sample.aortic_root_pressure_pa == pytest.approx(sample.pressure_pa)
        chamber_pressure = 120e6 * (sample.volume_m3 - 15e-6)
        assert sample.pressure_pa == pytest.approx(
            chamber_pressure * (1 - coefficient * sample.aortic_flow_m3_per_s)
        )
    assert result.conservation.arteries.residual_m3 == pytest.approx(0, abs=1e-14)
    assert result.conservation.ventricles['root'].residual_m3 == pytest.approx(0, abs=1e-14)


def test_reymond_coronary_modulation_preserves_outlet_resistance_ratio() -> None:
    base = WindkesselOutlet(2e8, 8e8, 3e-9, 0)
    model = CoronaryModulation(0.25, 0.25, 0.25, ventricular_scale=1 / 6)
    assert model.outlet(base, 0) == base
    outlet = model.outlet(base, 1)
    assert outlet.proximal_resistance == pytest.approx(base.proximal_resistance * (1 + 0.25 / 6))
    assert outlet.distal_resistance / outlet.proximal_resistance == pytest.approx(
        base.distal_resistance / base.proximal_resistance
    )
    assert outlet.compliance == pytest.approx(base.compliance * (1 - 0.25 / 6), abs=1e-16)


def _study(**changes: object) -> Study:
    return Study.model_validate(
        {
            'maximum_cell_widths_m': [0.03],
            'cfl': 0.35,
            'coronary_fractions': [0.25],
            'phase_intervals': 8,
            'harmonics': 1,
            'maximum_beats': 1,
            'periodicity_tolerance': 0.01,
            **changes,
        }
    )


def test_study_rejects_case_directory_collisions() -> None:
    with pytest.raises(ValueError, match='distinct case directories'):
        _study(maximum_cell_widths_m=[0.030000001, 0.030000002])


def test_study_resumes_committed_beat_after_report_failure(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    case = load_case('examples/prescribed-flow.json')
    sample = record_case(replace(case, end_time=1e-5), sample_intervals=2)
    calls = []

    def advance(
        _case: NetworkCase, previous: CompletedBeat | None, _study: Study, fingerprint: str
    ) -> CompletedBeat:
        number = previous.number + 1 if previous else 1
        calls.append(number)
        return CompletedBeat(
            schema_version=1,
            fingerprint=fingerprint,
            number=number,
            converged=False,
            periodicity=None,
            volume_residual_m3=0,
            result=sample,
            snapshot={},
            phase_profiles={},
        )

    def broken_report(_directory: Path, _beat: CompletedBeat) -> None:
        msg = 'interrupted report'
        raise OSError(msg)

    monkeypatch.setattr(reymond_study, '_advance_beat', advance)
    monkeypatch.setattr(reymond_study, '_publish_report', broken_report)
    with pytest.raises(OSError, match='interrupted report'):
        reymond_study.run_case(tmp_path, _study(), 0.03, 0.25)
    reports = []
    monkeypatch.setattr(
        reymond_study, '_publish_report', lambda _, beat: reports.append(beat.number)
    )
    summary = reymond_study.run_case(tmp_path, _study(maximum_beats=2), 0.03, 0.25)
    assert calls == reports == [1, 2]
    assert summary['beats'] == len(calls)
    with pytest.raises(ValueError, match='different Reymond run'):
        reymond_study.run_case(tmp_path, _study(cfl=0.4), 0.03, 0.25)

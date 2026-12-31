# ruff: noqa: INP001
"""Build the published ADAN56 network from the archived mesh and inflow tables."""

import json
from argparse import ArgumentParser
from bisect import bisect_right
from hashlib import sha256
from math import ceil, exp, fsum, isclose, isfinite, pi, sqrt
from pathlib import Path
from sys import stdout
from typing import Literal
from zipfile import ZipFile

from pydantic import Field, PositiveFloat, PositiveInt

from bohaemia.case import load_case
from bohaemia.case.__main__ import _write_result
from bohaemia.case._json import StrictDocument, read_document
from bohaemia.case._schema import CaseInput  # noqa: TC001
from bohaemia.case.results import CaseResult, record_case
from bohaemia.discretisation._quadratic import QUADRATIC_MIN_CELLS, THIRD_ORDER
from tools._benchmark_io import checksum, provenance, write_json

SOURCE = Path(__file__).resolve().parents[1] / 'assets' / 'adan56'
ASSET_INPUTS = tuple(SOURCE / name for name in ('mesh.txt', 'inflow.txt', 'fvm-reference.json'))
PROBES = (
    'aortic_arch_I',
    'thoracic_aorta_III',
    'abdominal_aorta_V',
    'common_carotid_R',
    'renal_R',
    'common_iliac_R',
    'internal_carotid_R',
    'radial_R',
    'internal_iliac_R',
    'posterior_interosseous_R',
    'femoral_R_II',
    'anterior_tibial_R',
)
DENSITY = 1040.0
DIASTOLIC_PRESSURE = 10_000.0
YOUNG_MODULUS = 225_000.0
CM_TO_M = 0.01
ML_TO_M3 = 1e-6
CGS_RESISTANCE_TO_SI = 1e5
CGS_COMPLIANCE_TO_SI = 1e-5
SOURCE_DOI = '10.6084/m9.figshare.1586944.v1'
ARCHIVE_SHA256 = 'd556b5d247e47db79707f5f3bd51934567f6d1b9f784e95d9774f0efb50c5723'
REFERENCE_START_S = 9.0
REFERENCE_STRIDE = 5  # Retain every fifth 1 ms sample from the final published beat.
MINIMUM_BEATS = 2
ORDER_COMPARISON_RUNS = 4
QUANTITIES = ('pressure_pa', 'flow_m3_per_s')


class _PublishedProbe(StrictDocument):
    pressure_pa: list[float]
    flow_m3_per_s: list[float]


class _PublishedReference(StrictDocument):
    schema_version: Literal[1]
    source_doi: str
    source_method: str
    source_cycle_start_s: float
    time_s: list[float]
    probes: dict[str, _PublishedProbe]


class _RunRecipe(StrictDocument):
    maximum_cell_width_m: PositiveFloat
    cfl: float = Field(gt=0, le=1)
    duration_s: PositiveFloat
    accuracy_order: Literal[1, 3]
    sample_intervals: PositiveInt
    mesh_accuracy_order: Literal[1, 3] | None = None


class _VerificationRecipe(StrictDocument):
    coarse: _RunRecipe
    fine: _RunRecipe
    lower_cfl: _RunRecipe


class _OrderRecipe(_VerificationRecipe):
    first_order: _RunRecipe


class _Recipes(StrictDocument):
    schema_version: Literal[1]
    verification: _VerificationRecipe
    order_comparison: _OrderRecipe


def _wall(radius_cm: float) -> dict[str, float | str]:
    thickness_ratio = 0.2802 * exp(-5.053 * radius_cm) + 0.1324 * exp(-0.1114 * radius_cm)
    return {
        'kind': 'square_root',
        'reference_area_m2': pi * (radius_cm * CM_TO_M) ** 2,
        'reference_pressure_pa': DIASTOLIC_PRESSURE,
        'reference_wave_speed_m_per_s': sqrt(2 * YOUNG_MODULUS * thickness_ratio / (3 * DENSITY)),
    }


def _inflow() -> list[list[float]]:
    return [
        [time, flow * ML_TO_M3]
        for time, flow in (
            map(float, line.split())
            for line in (SOURCE / 'inflow.txt').read_text(encoding='utf-8').splitlines()
        )
    ]


def case_document(
    *,
    maximum_cell_width_m: float,
    cfl: float,
    duration_s: float,
    accuracy_order: Literal[1, 3] = THIRD_ORDER,
    mesh_accuracy_order: Literal[1, 3] | None = None,
) -> dict[str, object]:
    """Convert the Boileau et al. tables to the version 1 network case format in SI."""
    if not isfinite(maximum_cell_width_m) or maximum_cell_width_m <= 0:
        msg = 'maximum cell width must be positive and finite'
        raise ValueError(msg)

    knots = _inflow()
    nodes: dict[str, dict[str, object]] = {
        '0': {
            'kind': 'prescribed_flow',
            'flow_m3_per_s': {'period_s': knots[-1][0], 'knots': knots},
        },
    }
    vessels: dict[str, dict[str, object]] = {}
    probes = {}
    for row in (SOURCE / 'mesh.txt').read_text(encoding='utf-8').splitlines():
        _, inlet, outlet, *parameters, name = row.split()
        length_cm, inlet_radius, outlet_radius, r1, r2, compliance = map(float, parameters)
        length = length_cm * CM_TO_M
        # An odd number of cells puts every published midpoint at a cell centre.
        cells = 2 * ceil((length / maximum_cell_width_m - 1) / 2) + 1
        if (mesh_accuracy_order or accuracy_order) == THIRD_ORDER:
            cells = max(QUADRATIC_MIN_CELLS, cells)
        vessel: dict[str, object] = {
            'inlet': inlet,
            'outlet': outlet,
            'length_m': length,
            'cells': cells,
            'wall': _wall(inlet_radius),
            'friction': {'dynamic_viscosity_pa_s': 0.004, 'profile_exponent': 2},
            'initial': {'pressure_pa': DIASTOLIC_PRESSURE, 'flow_m3_per_s': 0},
        }
        if inlet_radius != outlet_radius:
            vessel['outlet_wall'] = _wall(outlet_radius)
        nodes.setdefault(inlet, {'kind': 'lossless_junction'})
        if r1 > 0:
            nodes[outlet] = {
                'kind': 'windkessel',
                'proximal_resistance_pa_s_per_m3': r1 * CGS_RESISTANCE_TO_SI,
                'distal_resistance_pa_s_per_m3': r2 * CGS_RESISTANCE_TO_SI,
                'compliance_m3_per_pa': compliance * CGS_COMPLIANCE_TO_SI,
                'distal_pressure_pa': 0,
                'initial_capacitor_pressure_pa': DIASTOLIC_PRESSURE,
            }
        else:
            nodes.setdefault(outlet, {'kind': 'lossless_junction'})
        if name in PROBES:
            probes[name] = {'vessel': name, 'position_m': length / 2}
        vessels[name] = vessel

    simulation = {
        'start_time_s': 0,
        'end_time_s': duration_s,
        'cfl': cfl,
        'accuracy_order': accuracy_order,
    }
    return {
        'schema_version': 1,
        'density_kg_per_m3': DENSITY,
        'simulation': simulation,
        'nodes': nodes,
        'vessels': vessels,
        'probes': probes,
    }


def published_reference(archive: Path) -> dict[str, object]:
    """Extract the final published FVM beat in SI, sampled every 5 ms."""
    with archive.open('rb') as source:
        if sha256(source.read()).hexdigest() != ARCHIVE_SHA256:
            msg = 'expected the original version 1 ADAN56 archive from Figshare'
            raise ValueError(msg)
    with ZipFile(archive) as zipped:
        pressure, flow = (
            _last_cycle(zipped.read(f'Benchmark6_ADAN56/NumData/FVM_{name}.txt'))
            for name in ('P', 'Q')
        )
    times = [round(row[0] - REFERENCE_START_S, 3) for row in pressure]
    if [row[0] for row in pressure] != [row[0] for row in flow]:
        msg = 'pressure and flow reference clocks differ'
        raise ValueError(msg)
    return {
        'schema_version': 1,
        'source_doi': SOURCE_DOI,
        'source_method': 'FVM',
        'source_cycle_start_s': REFERENCE_START_S,
        'time_s': times,
        'probes': {
            name: {
                'pressure_pa': [row[i] * 1000 for row in pressure],
                'flow_m3_per_s': [row[i] * ML_TO_M3 for row in flow],
            }
            for i, name in enumerate(PROBES, start=1)
        },
    }


def _last_cycle(data: bytes) -> list[list[float]]:
    rows = (list(map(float, line.split())) for line in data.splitlines())
    retained = [row for row in rows if REFERENCE_START_S <= row[0] < REFERENCE_START_S + 1]
    return retained[::REFERENCE_STRIDE]


def _linear(times: list[float], values: list[float], time: float) -> float:
    if time < times[0] or time > times[-1]:
        msg = f'sample time {time:g} s is outside [{times[0]:g}, {times[-1]:g}] s'
        raise ValueError(msg)
    right = bisect_right(times, time)
    if right == len(times):
        return values[-1]
    left = right - 1
    weight = (time - times[left]) / (times[right] - times[left])
    return (1 - weight) * values[left] + weight * values[right]


def _errors(time: list[float], reference: list[float], simulated: list[float]) -> dict[str, float]:
    peak_ref = max(range(len(reference)), key=reference.__getitem__)
    peak_sim = max(range(len(simulated)), key=simulated.__getitem__)
    rms = _rms(reference, simulated)
    pulse_height = max(reference) - min(reference)
    return {
        'rms': rms,
        'rms_over_reference_range': rms / pulse_height,
        'peak_amplitude_error': simulated[peak_sim] - reference[peak_ref],
        'peak_time_error_s': time[peak_sim] - time[peak_ref],
    }


def _rms(left: list[float], right: list[float]) -> float:
    return sqrt(fsum((a - b) ** 2 for a, b in zip(left, right, strict=True)) / len(left))


def _waveforms(result: CaseResult, phase: list[float], start: float) -> dict[str, _PublishedProbe]:
    waveforms = {}
    for name in PROBES:
        columns = {}
        for field in QUANTITIES:
            values = [getattr(sample, field) for sample in result.probes[name].samples]
            columns[field] = [_linear(result.time_s, values, start + t) for t in phase]
        waveforms[name] = _PublishedProbe.model_validate(columns)
    return waveforms


def _waveform_rms(
    left: dict[str, _PublishedProbe],
    right: dict[str, _PublishedProbe],
) -> dict[str, dict[str, float]]:
    return {
        name: {
            field: _rms(getattr(left[name], field), getattr(right[name], field))
            for field in QUANTITIES
        }
        for name in PROBES
    }


def _summarise(result: CaseResult, reference: _PublishedReference) -> dict[str, object]:
    time = reference.time_s
    start = result.time_s[-1] - 1
    if start - 1 < result.time_s[0]:
        msg = 'at least two complete beats are required for the periodicity comparison'
        raise ValueError(msg)
    waveforms = _waveforms(result, time, start)
    previous = _waveforms(result, time, start - 1)
    return {
        'accepted_steps': result.accepted_steps,
        'cycle_start_s': start,
        'arterial_volume_residual_m3': result.conservation.arteries.residual_m3,
        'maximum_junction_residual_m3': max(
            map(abs, result.conservation.junction_residual_m3.values())
        ),
        'periodicity_rms_si': _waveform_rms(waveforms, previous),
        'published_errors_si': {
            name: {
                field: _errors(
                    time, getattr(reference.probes[name], field), getattr(waveforms[name], field)
                )
                for field in QUANTITIES
            }
            for name in PROBES
        },
    }


def compare(coarse: CaseResult, fine: CaseResult, lower_cfl: CaseResult) -> dict[str, object]:
    """Compare periodic literature waveforms and isolate spatial and temporal refinement."""
    reference = read_document(_PublishedReference, SOURCE / 'fvm-reference.json')
    time = reference.time_s
    coarse_final = _waveforms(coarse, time, coarse.time_s[-1] - 1)
    fine_final = _waveforms(fine, time, fine.time_s[-1] - 1)
    return {
        'schema_version': 1,
        'time_s': time,
        'coarse_grid': _summarise(coarse, reference),
        'fine_grid': _summarise(fine, reference),
        'spatial_change_final_beat_rms_si': _waveform_rms(coarse_final, fine_final),
        'temporal_change_first_beat_rms_si': _waveform_rms(
            _waveforms(coarse, time, 0),
            _waveforms(lower_cfl, time, 0),
        ),
        'fine_grid_probes_si': {name: probe.model_dump() for name, probe in fine_final.items()},
    }


def compare_orders(
    coarse: CaseResult, fine: CaseResult, lower_cfl: CaseResult, first_order: CaseResult
) -> dict[str, object]:
    """Compare third-order refinement and the matched-mesh first-order control."""
    reference = read_document(_PublishedReference, SOURCE / 'fvm-reference.json')
    runs = {
        'third_order_coarse': coarse,
        'third_order_fine': fine,
        'third_order_fine_lower_cfl': lower_cfl,
        'first_order_fine': first_order,
    }
    waves = {
        name: _waveforms(result, reference.time_s, result.time_s[-1] - 1)
        for name, result in runs.items()
    }
    return {
        'schema_version': 1,
        'time_s': reference.time_s,
        'runs': {name: _summarise(result, reference) for name, result in runs.items()},
        'spatial_change_final_beat_rms_si': _waveform_rms(
            waves['third_order_coarse'], waves['third_order_fine']
        ),
        'temporal_change_final_beat_rms_si': _waveform_rms(
            waves['third_order_fine'], waves['third_order_fine_lower_cfl']
        ),
        'change_with_order_final_beat_rms_si': _waveform_rms(
            waves['first_order_fine'], waves['third_order_fine']
        ),
        'reference_probes_si': {
            name: probe.model_dump() for name, probe in reference.probes.items()
        },
        'probes_si': {
            run: {name: probe.model_dump() for name, probe in probes.items()}
            for run, probes in waves.items()
        },
    }


def _recipe_case(run: _RunRecipe) -> dict[str, object]:
    return case_document(
        maximum_cell_width_m=run.maximum_cell_width_m,
        cfl=run.cfl,
        duration_s=run.duration_s,
        accuracy_order=run.accuracy_order,
        mesh_accuracy_order=run.mesh_accuracy_order,
    )


class RunManifest(StrictDocument):
    """Resolved data and simulation clock associated with one ADAN56 result."""

    schema_version: Literal[1]
    case: CaseInput
    sample_intervals: PositiveInt
    provenance: dict
    result_sha256: str


def validate_run(
    result: CaseResult, case: CaseInput, start: float, end: float, intervals: int
) -> None:
    """Check the common clock and probe positions against the resolved case."""
    expected = [start + (end - start) * (i / intervals) for i in range(intervals)] + [end]
    if len(result.time_s) != len(expected) or not all(
        isclose(actual, target, abs_tol=1e-12, rel_tol=0)
        for actual, target in zip(result.time_s, expected, strict=True)
    ):
        msg = f'ADAN56 result does not cover the configured sample grid from {start:g} to {end:g} s'
        raise ValueError(msg)
    if (
        set(result.probes) != set(PROBES)
        or set(result.probes) != set(case.probes)
        or any(
            (trace.vessel, trace.position_m)
            != (case.probes[name].vessel, case.probes[name].position_m)
            for name, trace in result.probes.items()
        )
    ):
        msg = 'ADAN56 result probe locations differ from the resolved case'
        raise ValueError(msg)


def validate_controls(baseline: CaseInput, candidate: CaseInput, *, spatial: bool = False) -> None:
    """Require identical model inputs, allowing cell counts to vary on refinement."""
    excluded = (
        {'simulation': True, 'vessels': {'__all__': {'cells'}}} if spatial else {'simulation': True}
    )
    if baseline.model_dump(exclude=excluded) != candidate.model_dump(exclude=excluded):
        msg = 'ADAN56 cases differ in model inputs, probes or the controlled mesh'
        raise ValueError(msg)


def compare_files(paths: tuple[Path, ...]) -> dict[str, object]:
    """Load and verify result receipts before comparing refinement runs."""
    results, manifests = [], []
    for path in paths:
        receipt = path.with_suffix('.manifest.json')
        if not receipt.is_file():
            msg = f'{path} has no manifest. Regenerate it with the ADAN56 study command.'
            raise ValueError(msg)
        manifest = read_document(RunManifest, receipt)
        if checksum(path) != manifest.result_sha256:
            msg = f'{path} does not match its recorded checksum'
            raise ValueError(msg)
        result = read_document(CaseResult, path)
        clock = manifest.case.simulation
        validate_run(
            result, manifest.case, clock.start_time_s, clock.end_time_s, manifest.sample_intervals
        )
        results.append(result)
        manifests.append(manifest)

    coarse, fine, lower = manifests[:3]
    start = coarse.case.simulation.start_time_s
    duration = coarse.case.simulation.end_time_s - start
    cfl = coarse.case.simulation.cfl
    order = coarse.case.simulation.accuracy_order
    if start != 0 or duration < MINIMUM_BEATS or duration % 1:
        msg = 'ADAN56 comparison requires whole beats from phase zero'
        raise ValueError(msg)
    intervals = coarse.sample_intervals / duration
    ordered = len(paths) == ORDER_COMPARISON_RUNS
    roles = [(fine, coarse, True, duration, cfl, order)]
    roles.append(
        (lower, fine if ordered else coarse, False, duration if ordered else 1, cfl / 2, order)
    )
    if ordered:
        roles.append((manifests[3], fine, False, duration, cfl, 1))
    for manifest, baseline, spatial, end, expected_cfl, expected_order in roles:
        validate_controls(baseline.case, manifest.case, spatial=spatial)
        clock = manifest.case.simulation
        if (
            (clock.start_time_s, clock.end_time_s, clock.cfl, clock.accuracy_order)
            != (start, end, expected_cfl, expected_order)
            or manifest.sample_intervals != intervals * end
            or manifest.provenance != coarse.provenance
        ):
            msg = 'ADAN56 comparison has incompatible clocks, solver settings or source inputs'
            raise ValueError(msg)
    if (
        order != (3 if ordered else 1)
        or not all(
            coarse.case.vessels[name].cells <= vessel.cells
            for name, vessel in fine.case.vessels.items()
        )
        or coarse.case.vessels == fine.case.vessels
    ):
        msg = 'ADAN56 comparison requires the expected integration order and finer mesh'
        raise ValueError(msg)
    if ordered:
        return compare_orders(results[0], results[1], results[2], results[3])
    return compare(results[0], results[1], results[2])


def run_study(name: Literal['verification', 'order-comparison'], output: Path) -> None:
    """Run a registered ADAN56 recipe and save the resolved cases and comparison."""
    recipes = read_document(_Recipes, SOURCE / 'recipes.json')
    recipe = recipes.verification if name == 'verification' else recipes.order_comparison
    runs = {'coarse': recipe.coarse, 'fine': recipe.fine, 'lower_cfl': recipe.lower_cfl}
    if isinstance(recipe, _OrderRecipe):
        runs['first_order'] = recipe.first_order

    output.mkdir(exist_ok=True, parents=True)
    _write_result(output / 'recipe.json', recipe.model_dump_json(indent=2) + '\n')
    info = provenance(*ASSET_INPUTS, SOURCE / 'recipes.json')
    paths = []
    for role, run in runs.items():
        case_path = output / f'{role}.json'
        document = _recipe_case(run)
        write_json(case_path, document)
        stdout.write(f'Running {role} for {run.duration_s:g} s\n')
        stdout.flush()
        result = record_case(load_case(case_path), sample_intervals=run.sample_intervals)
        path = output / f'{role}-results.json'
        write_json(path, result.model_dump())
        write_json(
            path.with_suffix('.manifest.json'),
            {
                'schema_version': 1,
                'case': document,
                'sample_intervals': run.sample_intervals,
                'provenance': info,
                'result_sha256': checksum(path),
            },
        )
        paths.append(path)

    report = compare_files(tuple(paths))
    path = output / 'comparison.json'
    _write_result(path, json.dumps(report, indent=2, allow_nan=False) + '\n')
    stdout.write(f'Wrote {path}\n')


def main() -> None:
    """Create case inputs, extract published traces and compare solved outputs."""
    parser = ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    case = commands.add_parser('case')
    case.add_argument('output', type=Path)
    case.add_argument('--maximum-cell-width-m', type=float, default=0.01)
    case.add_argument('--cfl', type=float, default=0.8)
    case.add_argument('--duration-s', type=float, default=8.0)
    case.add_argument('--accuracy-order', type=int, choices=(1, 3), default=THIRD_ORDER)
    extract = commands.add_parser('reference')
    extract.add_argument('archive', type=Path)
    extract.add_argument('output', type=Path)
    report = commands.add_parser('compare')
    report.add_argument('coarse', type=Path)
    report.add_argument('fine', type=Path)
    report.add_argument('lower_cfl', type=Path)
    report.add_argument('output', type=Path)
    orders = commands.add_parser('compare-orders')
    orders.add_argument('coarse', type=Path)
    orders.add_argument('fine', type=Path)
    orders.add_argument('lower_cfl', type=Path)
    orders.add_argument('first_order', type=Path)
    orders.add_argument('output', type=Path)
    study = commands.add_parser('study')
    study.add_argument('name', choices=('verification', 'order-comparison'))
    study.add_argument('output', type=Path, help='Directory for resolved cases, traces and report')
    arguments = parser.parse_args()
    if arguments.command == 'study':
        run_study(arguments.name, arguments.output)
        return
    if arguments.command == 'reference':
        data = published_reference(arguments.archive)
    elif arguments.command == 'compare':
        data = compare_files((arguments.coarse, arguments.fine, arguments.lower_cfl))
    elif arguments.command == 'compare-orders':
        data = compare_files(
            (arguments.coarse, arguments.fine, arguments.lower_cfl, arguments.first_order)
        )
    else:
        data = case_document(
            maximum_cell_width_m=arguments.maximum_cell_width_m,
            cfl=arguments.cfl,
            duration_s=arguments.duration_s,
            accuracy_order=arguments.accuracy_order,
        )
    arguments.output.parent.mkdir(exist_ok=True, parents=True)
    arguments.output.write_text(
        json.dumps(data, indent=2, allow_nan=False) + '\n', encoding='utf-8'
    )


if __name__ == '__main__':
    main()

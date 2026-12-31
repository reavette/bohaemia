# ruff: noqa: INP001
"""Reproduce the four-grid third-order ADAN56 study or analyse its archived beats."""

import json
from argparse import ArgumentParser
from dataclasses import replace
from itertools import pairwise
from pathlib import Path
from sys import stdout
from typing import Literal

from pydantic import Field, PositiveFloat, PositiveInt

from bohaemia.case import load_case
from bohaemia.case._json import StrictDocument, read_document
from bohaemia.case._schema import CaseInput
from bohaemia.case.results import CaseResult, record_case_with_state
from tools._benchmark_io import checksum, provenance, write_json
from tools.adan56_benchmark import (
    ASSET_INPUTS,
    PROBES,
    QUANTITIES,
    SOURCE,
    _errors,
    _PublishedReference,
    _waveform_rms,
    _waveforms,
    case_document,
    validate_controls,
    validate_run,
)

RECIPE = SOURCE / 'third-order-refinement.json'


class Recipe(StrictDocument):
    """Grid, clock and acceptance limits used for the refinement study."""

    schema_version: Literal[1]
    maximum_cell_widths_m: list[PositiveFloat] = Field(min_length=2)
    cfl: float = Field(gt=0, le=1)
    beats: int = Field(ge=2)
    sample_intervals: PositiveInt
    pressure_periodicity_pa: PositiveFloat
    flow_periodicity_m3_per_s: PositiveFloat
    volume_tolerance_m3: PositiveFloat
    maximum_temporal_to_spatial_rms: float = Field(gt=0, lt=1)


def run(output: Path, recipe: Recipe, info: dict) -> None:
    """Run each grid from rest and replay the final beat at half CFL."""
    paths = [
        output / 'runs' / f'cfl-{recipe.cfl:g}' / f'{width * 1000:g}mm'
        for width in recipe.maximum_cell_widths_m
    ]
    for width, directory in zip(recipe.maximum_cell_widths_m, paths, strict=True):
        case_path = directory / 'case.json'
        write_json(
            case_path,
            case_document(
                maximum_cell_width_m=width,
                cfl=recipe.cfl,
                duration_s=recipe.beats,
            ),
        )
        case = load_case(case_path)
        initial = case.initial
        for number in range(1, recipe.beats + 1):
            stdout.write(f'{width * 1000:g} mm, beat {number}/{recipe.beats}\n')
            stdout.flush()
            beat = replace(case, initial=initial, end_time=float(number))
            result, initial = record_case_with_state(beat, sample_intervals=recipe.sample_intervals)
            if number >= recipe.beats - 1:
                write_json(
                    directory / f'beat-{number:02}.json',
                    {
                        'revision': info['revision'],
                        'result': result.model_dump(),
                    },
                )
            if directory == paths[-1] and number == recipe.beats:
                replay_dir = directory / f'replay-{recipe.cfl / 2:g}'
                document = case_document(
                    maximum_cell_width_m=width,
                    cfl=recipe.cfl / 2,
                    duration_s=recipe.beats,
                )
                write_json(replay_dir / 'case.json', document)
                replay_case = replace(beat, solver=replace(beat.solver, cfl=recipe.cfl / 2))
                replay, _ = record_case_with_state(
                    replay_case, sample_intervals=recipe.sample_intervals
                )
                write_json(
                    replay_dir / f'beat-{number:02}.json',
                    {
                        'revision': info['revision'],
                        'result': replay.model_dump(),
                    },
                )


def pool_maximum(left: dict, right: dict) -> dict[str, float]:
    """Take the maximum waveform RMS across all twelve probe sites."""
    by_site = _waveform_rms(left, right)
    return {field: max(values[field] for values in by_site.values()) for field in QUANTITIES}


def read_beats(  # noqa: PLR0913
    folder: Path,
    numbers: list[int],
    case: CaseInput,
    recipe: Recipe,
    revision: str | None,
    phase: list[float],
) -> tuple[list[dict], float, dict[str, str]]:
    """Read and validate each sampled beat and its conservation budget."""
    beat_waves, residuals, digests = [], [], {}
    for number in numbers:
        beat_path = folder / f'beat-{number:02}.json'
        saved = json.loads(beat_path.read_bytes())
        if saved['revision'] != revision:
            msg = f'{beat_path} has a different numerical source revision'
            raise ValueError(msg)
        result = CaseResult.model_validate(saved['result'])
        validate_run(result, case, number - 1, number, recipe.sample_intervals)
        budget = result.conservation
        if budget.network is None:
            msg = f'{beat_path} has no whole-network volume balance'
            raise ValueError(msg)
        residuals.extend(
            abs(value)
            for value in (
                budget.network.residual_m3,
                budget.arteries.residual_m3,
                *budget.junction_residual_m3.values(),
                *(item.residual_m3 for item in budget.vessels.values()),
                *(item.residual_m3 for item in budget.windkessels.values()),
            )
        )
        beat_waves.append(_waveforms(result, phase, number - 1))
        digests[beat_path.name] = checksum(beat_path)
    return beat_waves, max(residuals), digests


def report(archive: Path, recipe: Recipe) -> dict:
    """Check the archived inputs, periodicity, conservation and numerical refinement."""
    info = json.loads((archive / 'manifest.json').read_bytes())
    if info['reference_sha256'] != checksum(SOURCE / 'fvm-reference.json'):
        msg = 'ADAN56 archive uses a different published reference'
        raise ValueError(msg)
    reference = read_document(_PublishedReference, SOURCE / 'fvm-reference.json')
    phase = reference.time_s
    waves, records = [], []
    control = None
    for width in [*recipe.maximum_cell_widths_m, recipe.maximum_cell_widths_m[-1]]:
        replay = len(waves) == len(recipe.maximum_cell_widths_m)
        cfl = recipe.cfl / 2 if replay else recipe.cfl
        folder = archive / 'runs' / f'cfl-{recipe.cfl:g}' / f'{width * 1000:g}mm'
        if replay:
            folder /= f'replay-{cfl:g}'
        path = folder / 'case.json'
        case = read_document(CaseInput, path)
        if control is not None:
            validate_controls(control, case, spatial=not replay)
        clock = case.simulation
        if (clock.start_time_s, clock.end_time_s, clock.cfl, clock.accuracy_order) != (
            0,
            recipe.beats,
            cfl,
            3,
        ):
            msg = f'{path} differs from the refinement recipe'
            raise ValueError(msg)
        cells = sum(vessel.cells for vessel in case.vessels.values())
        recorded_width = max(vessel.length_m / vessel.cells for vessel in case.vessels.values())
        if recorded_width > width + 1e-12 or (
            records and not replay and cells <= records[-1]['cells']
        ):
            msg = f'{path} does not refine to the declared mesh width'
            raise ValueError(msg)
        numbers = [recipe.beats] if replay else [recipe.beats - 1, recipe.beats]
        beat_waves, maximum_residual, digests = read_beats(
            folder, numbers, case, recipe, info['revision'], phase
        )
        waves.append(beat_waves[-1])
        records.append(
            {
                'cells': cells,
                'maximum_cell_width_m': width,
                'cfl': cfl,
                'case_sha256': checksum(path),
                'beat_sha256': digests,
                'maximum_residual_m3': maximum_residual,
                'periodicity_rms_si': None if replay else pool_maximum(*beat_waves),
            }
        )
        control = case

    spatial = [pool_maximum(a, b) for a, b in pairwise(waves[:-1])]
    temporal = pool_maximum(waves[-2], waves[-1])
    fine = waves[-2]
    metrics = {
        name: {
            field: _errors(
                phase, getattr(reference.probes[name], field), getattr(fine[name], field)
            )
            for field in QUANTITIES
        }
        for name in PROBES
    }
    pressure, flow = QUANTITIES
    periodic = records[-2]['periodicity_rms_si']
    return {
        'schema_version': 1,
        'provenance': info,
        'recipe': recipe.model_dump(),
        'runs': records,
        'phase_s': phase,
        'successive_mesh_rms_si': spatial,
        'half_cfl_rms_si': temporal,
        'published_errors_si': metrics,
        'fine_probes_si': {name: trace.model_dump() for name, trace in fine.items()},
        'passes': (
            periodic[pressure] <= recipe.pressure_periodicity_pa
            and periodic[flow] <= recipe.flow_periodicity_m3_per_s
            and max(record['maximum_residual_m3'] for record in records)
            <= recipe.volume_tolerance_m3
            and all(
                temporal[field] <= recipe.maximum_temporal_to_spatial_rms * spatial[-1][field]
                for field in QUANTITIES
            )
        ),
    }


def main() -> None:
    """Run the numerical study or condense the archived results into one report."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('build/adan56-third-order'))
    parser.add_argument(
        '--archive', type=Path, help='Use saved beat records instead of integrating'
    )
    args = parser.parse_args()
    recipe = read_document(Recipe, RECIPE)
    if not all(a > b for a, b in pairwise(recipe.maximum_cell_widths_m)):
        msg = 'ADAN56 grid caps must decrease in refinement order'
        raise ValueError(msg)
    if args.archive is None:
        args.output.mkdir(parents=True, exist_ok=False)
        info = provenance(RECIPE, *ASSET_INPUTS)
        info['reference_sha256'] = checksum(SOURCE / 'fvm-reference.json')
        write_json(args.output / 'manifest.json', info)
        run(args.output, recipe, info)
    result = report(args.archive or args.output, recipe)
    write_json(args.output / 'comparison.json', result)
    if not result['passes']:
        msg = 'ADAN56 refinement did not meet the recorded limits'
        raise SystemExit(msg)


if __name__ == '__main__':
    main()

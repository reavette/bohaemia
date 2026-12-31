# ruff: noqa: INP001
"""Compare archived coupled flow with published flow at segment 95."""

import json
import sys
from argparse import ArgumentParser
from copy import deepcopy
from hashlib import sha256
from math import isclose, sqrt
from pathlib import Path
from statistics import fmean

from bohaemia.case import load_case
from bohaemia.case.results import CaseResult
from tools._benchmark_io import write_json
from tools.reymond_benchmark import ML, PERIOD
from tools.reymond_comparison import QUANTITIES, _mean, compare, model_waveforms
from tools.reymond_study import (
    CompletedBeat,
    Study,
    _advance_beat,
    _identity,
    _latest_beat,
    _Station,
)

ASCENDING_SEGMENT = '95'
ASCENDING_SITE = 'ascending_aorta'
UPSTREAM_SEGMENTS = {'1', '96', '97', '98', '99'}
SELF_MEAN_TOLERANCE = 0.01
SELF_WAVEFORM_TOLERANCE = 0.02


def _cut_case(document: dict, knots: list[list[float]]) -> dict:
    cut = deepcopy(document)
    vessels = cut['vessels']
    for name in UPSTREAM_SEGMENTS:
        del vessels[name]
    names = {vessel[end] for vessel in vessels.values() for end in ('inlet', 'outlet')}
    cut['nodes'] = {name: node for name, node in cut['nodes'].items() if name in names}
    cut['nodes'][vessels[ASCENDING_SEGMENT]['inlet']] = {
        'kind': 'prescribed_flow',
        'flow_m3_per_s': {'period_s': PERIOD, 'knots': knots},
    }
    return cut


def _self_knots(seed: CompletedBeat, study: Study) -> list[list[float]]:
    flow = seed.phase_profiles[ASCENDING_SEGMENT][0].flow
    if len(flow) != study.phase_intervals:
        msg = 'the coupled inlet trace does not match the saved phase grid'
        raise ValueError(msg)
    return [[PERIOD * index / len(flow), value] for index, value in enumerate(flow)] + [
        [PERIOD, flow[0]],
    ]


def _published_knots() -> list[list[float]]:
    trace = model_waveforms()['4A']
    if trace.time[0] != 0 or trace.time[-1] != PERIOD or trace.values[0] != trace.values[-1]:
        msg = 'Figure 4A must cover a continuous periodic beat'
        raise ValueError(msg)
    return [[time, value * ML] for time, value in zip(trace.time, trace.values, strict=True)]


def _self_errors(result: CaseResult, baseline: CaseResult) -> dict[str, dict[str, float]]:
    errors = {}
    for panel, waveform in model_waveforms().items():
        if waveform.site == ASCENDING_SITE:
            continue
        name = waveform.site
        field, _, _ = QUANTITIES[waveform.quantity]
        reference = [getattr(row, field) for row in baseline.probes[name].samples]
        replay = [getattr(row, field) for row in result.probes[name].samples]
        squared = [(old - new) ** 2 for old, new in zip(reference, replay, strict=True)]
        errors[panel] = {
            'mean_relative_error': abs(_mean(replay) - _mean(reference)) / abs(_mean(reference)),
            'rms_over_pulse_range': sqrt(fmean(squared)) / (max(reference) - min(reference)),
        }
    return errors


def _prepare(directory: Path, source: Path, study: Study, document: dict) -> tuple[Path, str]:
    identity = _identity(document, study, 0.0)
    identity['seed_sha256'] = sha256(source.read_bytes()).hexdigest()
    baseline = source.with_name('beat.json')
    if baseline.is_file():
        identity['baseline_sha256'] = sha256(baseline.read_bytes()).hexdigest()
    identity['runner_sha256'] = sha256(Path(__file__).read_bytes()).hexdigest()
    fingerprint = sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    manifest = directory / 'manifest.json'
    write_json(manifest, {'fingerprint': fingerprint, 'inputs': identity}, create_only=True)
    if json.loads(manifest.read_text())['fingerprint'] != fingerprint:
        msg = f'{directory} has checkpoints from a different replay'
        raise ValueError(msg)
    case_path = directory / 'case.json'
    write_json(case_path, document, create_only=True)
    if json.loads(case_path.read_text()) != document:
        msg = f'{case_path} does not match the replay manifest'
        raise ValueError(msg)
    return case_path, fingerprint


def _read_source(source: Path) -> tuple[CompletedBeat, Study, dict]:
    raw = json.loads(source.read_text())
    if 'recipe' in raw:
        controls = raw['recipe']
        directory = source.parent
        beat = CompletedBeat(
            schema_version=1,
            fingerprint=sha256(source.read_bytes()).hexdigest(),
            number=raw['beat'],
            converged=raw['summary']['converged'],
            periodicity=raw['summary']['periodicity'],
            volume_residual_m3=raw['summary']['volume_residual_m3'],
            result=CaseResult.model_validate_json((directory / 'beat.json').read_bytes()),
            snapshot=raw['snapshot'],
            phase_profiles={
                name: tuple(_Station(*map(tuple, row)) for row in values)
                for name, values in raw['phase_profiles'].items()
            },
        )
    else:
        directory = source.parent.parent
        controls = json.loads((directory / 'manifest.json').read_text())['inputs']
        beat = CompletedBeat.model_validate_json(source.read_bytes())

    if (
        not beat.converged
        or controls['coronary_fraction'] != 0
        or controls['controls'].get('parabolic_control', False)
    ):
        msg = 'use a converged viscoelastic checkpoint with zero coronary modulation'
        raise ValueError(msg)
    if not isclose(beat.result.time_s[-1], beat.snapshot['time'], rel_tol=0, abs_tol=1e-12):
        msg = 'the coupled result must end at the supplied checkpoint'
        raise ValueError(msg)
    # Current manifests exclude the sweep and budget fields from the numerical identity.
    settings = {
        'maximum_cell_widths_m': [0.03],
        'coronary_fractions': [0.0],
        'maximum_beats': 12,
        **controls['controls'],
    }
    return beat, Study.model_validate(settings), json.loads((directory / 'case.json').read_text())


def _seed_beat(seed: CompletedBeat, document: dict) -> CompletedBeat:
    snapshot = seed.snapshot
    return CompletedBeat(
        schema_version=1,
        fingerprint=seed.fingerprint,
        number=seed.number,
        converged=False,
        periodicity=None,
        volume_residual_m3=seed.volume_residual_m3,
        result=seed.result,
        snapshot={
            'time': snapshot['time'],
            'states': {name: snapshot['states'][name] for name in document['vessels']},
            'capacitor_pressures': {
                name: value
                for name, value in snapshot['capacitor_pressures'].items()
                if name in document['nodes']
            },
            'ventricular_states': {},
            'wall_histories': {
                name: value
                for name, value in snapshot['wall_histories'].items()
                if name in document['vessels']
            },
        },
        phase_profiles={name: seed.phase_profiles[name] for name in document['vessels']},
    )


def _run(
    directory: Path,
    source: Path,
    study: Study,
    start: CompletedBeat,
    document: dict,
) -> CompletedBeat:
    case_path, fingerprint = _prepare(directory, source, study, document)
    base = load_case(case_path)
    beat = _latest_beat(directory) or start.model_copy(update={'fingerprint': fingerprint})
    if beat.fingerprint != fingerprint:
        msg = f'{directory} contains a beat from a different replay'
        raise ValueError(msg)
    limit = start.number + study.maximum_beats

    def progress(time: float) -> None:
        station = time / (PERIOD / 8)
        if isclose(station, round(station), rel_tol=0, abs_tol=1e-9):
            sys.stdout.write(f'{directory.name} reached {time:.3f} s\n')
            sys.stdout.flush()

    while beat.number < limit and not beat.converged:
        sys.stdout.write(f'{directory.name} starting beat {beat.number + 1} of {limit}\n')
        sys.stdout.flush()
        beat = _advance_beat(base, beat, study, fingerprint, progress=progress)
        path = directory / 'beats' / f'beat-{beat.number:08d}.json'
        write_json(path, beat.model_dump(mode='json'), create_only=True)
        sys.stdout.write(f'{directory.name} beat {beat.number}, periodicity {beat.periodicity}\n')
        sys.stdout.flush()
    write_json(
        directory / 'comparison.json',
        compare(directory, beat.result, periodic=beat.converged, prescribed_site=ASCENDING_SITE),
    )
    return beat


def main() -> None:
    """Reuse one complete coupled beat to initialise both boundary replays."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--checkpoint', type=Path, required=True)
    parser.add_argument('--output', type=Path, default=Path('build/reymond-inflow'))
    args = parser.parse_args()
    source = args.checkpoint
    seed, study, document = _read_source(source)
    cut = _cut_case(document, _self_knots(seed, study))
    start = _seed_beat(seed, cut)
    self_replay = _run(args.output / 'self', source, study, start, cut)
    errors = _self_errors(self_replay.result, seed.result)
    passed = self_replay.converged and all(
        row['mean_relative_error'] <= SELF_MEAN_TOLERANCE
        and row['rms_over_pulse_range'] <= SELF_WAVEFORM_TOLERANCE
        for row in errors.values()
    )
    write_json(args.output / 'self-check.json', {'passed': passed, 'probes': errors})
    if not passed:
        msg = 'self replay exceeded its tolerances'
        raise ValueError(msg)
    published = _run(
        args.output / 'published', source, study, start, _cut_case(document, _published_knots())
    )
    write_json(
        args.output / 'summary.json',
        {
            name: {
                'beats': beat.number - start.number,
                'converged': beat.converged,
                'periodicity': beat.periodicity,
                'volume_residual_m3': beat.volume_residual_m3,
            }
            for name, beat in (('self', self_replay), ('published', published))
        },
    )
    if not published.converged:
        msg = 'published-inflow replay reached its beat limit before periodicity'
        raise ValueError(msg)


if __name__ == '__main__':
    main()

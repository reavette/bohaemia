# ruff: noqa: INP001
"""Run the periodic Reymond reconstruction and generate its reference comparison."""

import json
import platform
import sys
from argparse import ArgumentParser
from bisect import bisect_right
from dataclasses import asdict, replace
from functools import partial
from hashlib import sha256
from itertools import pairwise
from math import pi, sqrt
from pathlib import Path
from statistics import fmean
from typing import TYPE_CHECKING, Annotated, Literal, NamedTuple

from pydantic import Field, model_validator

from bohaemia._periodic import phase_time
from bohaemia.boundary_conditions import VentricularInletState
from bohaemia.case import load_case
from bohaemia.case._json import StrictDocument
from bohaemia.case.results import CaseResult, record_case_with_state
from bohaemia.discretisation import ElasticFiniteVolume
from bohaemia.discretisation._quadratic import gauss_positions
from bohaemia.heart.reymond import CoronaryDrive, CoronaryModulation
from bohaemia.heart.valves import ValveState
from bohaemia.network import NetworkSnapshot
from bohaemia.vessel import VesselState
from bohaemia.vessel.reymond import HolensteinHistory
from bohaemia.vessel.wall import ReymondElasticWallLaw
from bohaemia.vessel.womersley import WomersleyForcing, periodic_wall_forcing
from tools._benchmark_io import write_json as _write
from tools.reymond_benchmark import (
    ASSETS,
    DENSITY,
    E_MAX,
    ML,
    MMHG,
    PERIOD,
    VISCOSITY,
    case_document,
    elastance_knots,
)
from tools.reymond_comparison import compare

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from bohaemia.case import NetworkCase
    from bohaemia.network import ElasticNetworkSolver, VesselPhaseProfile
    from bohaemia.vessel.womersley import WomersleySample

CORONARY_VENTRICULAR_SCALES = {'96': 1 / 6, '97': 1.0, '98': 1.0, '99': 1.0}
FULL_FORCE_MINIMUM_BEATS = 3


class Study(StrictDocument):
    """Mesh, harmonic truncation and periodicity controls for the study."""

    maximum_cell_widths_m: Annotated[list[Annotated[float, Field(gt=0)]], Field(min_length=1)]
    cfl: Annotated[float, Field(gt=0, le=1)]
    coronary_fractions: Annotated[list[Annotated[float, Field(ge=0, lt=1)]], Field(min_length=1)]
    phase_intervals: Annotated[int, Field(ge=4)]
    harmonics: Annotated[int, Field(ge=1)]
    maximum_beats: Annotated[int, Field(ge=1)]
    periodicity_tolerance: Annotated[float, Field(gt=0, lt=1)]
    parabolic_control: bool = False

    @model_validator(mode='after')
    def check_phase_grid(self) -> Study:
        """Resolve the squared velocity harmonics and require distinct case directories."""
        count = self.phase_intervals
        if count & (count - 1) or 4 * self.harmonics >= count:
            msg = 'use a power-of-two phase grid with squared-velocity harmonics below Nyquist'
            raise ValueError(msg)
        names = [
            _case_name(width, fraction)
            for width in self.maximum_cell_widths_m
            for fraction in self.coronary_fractions
        ]
        if len(set(names)) != len(names):
            msg = 'mesh widths and coronary fractions must identify distinct case directories'
            raise ValueError(msg)
        if self.parabolic_control and self.coronary_fractions != [0.0]:
            msg = 'the elastic control requires an unmodulated coronary network'
            raise ValueError(msg)
        return self


class _Station(NamedTuple):
    area: tuple[float, ...]
    flow: tuple[float, ...]
    pressure: tuple[float, ...]


type Beat = dict[str, tuple[_Station, ...]]


class CompletedBeat(StrictDocument):
    """Authoritative checkpoint and diagnostics for one accepted beat."""

    schema_version: Literal[1]
    fingerprint: str
    number: Annotated[int, Field(gt=0)]
    converged: bool
    periodicity: dict[str, float] | None
    volume_residual_m3: float
    result: CaseResult
    snapshot: dict
    phase_profiles: Beat


def _identity(document: dict[str, object], study: Study, fraction: float) -> dict[str, object]:
    root = ASSETS.parents[1]
    sources = [
        *sorted((root / 'src' / 'bohaemia').rglob('*.py')),
        ASSETS / 'elastance.csv',
        ASSETS / 'model-waveforms.csv',
        ASSETS / 'reference.json',
        root / 'uv.lock',
        *(
            root / 'tools' / name
            for name in (
                'reymond_benchmark.py',
                'reymond_comparison.py',
                'reymond_data.py',
                'reymond_study.py',
            )
        ),
    ]
    excluded_controls = {'maximum_beats', 'coronary_fractions', 'maximum_cell_widths_m'}
    if not study.parabolic_control:
        excluded_controls.add('parabolic_control')
    return {
        'case': document,
        'coronary_fraction': fraction,
        'controls': study.model_dump(exclude=excluded_controls),
        'python': platform.python_version(),
        'sources': {
            str(path.relative_to(root)): sha256(path.read_bytes()).hexdigest() for path in sources
        },
    }


def _read_beat(path: Path) -> CompletedBeat:
    return CompletedBeat.model_validate_json(path.read_text(encoding='utf-8'))


def _latest_beat(directory: Path) -> CompletedBeat | None:
    records = sorted((directory / 'beats').glob('beat-*.json'))
    return _read_beat(records[-1]) if records else None


def _publish_report(directory: Path, beat: CompletedBeat) -> None:
    report = directory / 'reports' / f'beat-{beat.number:08d}'
    report.mkdir(parents=True, exist_ok=True)
    _write(report / 'comparison.json', compare(report, beat.result, periodic=beat.converged))


def _elastance(time: float) -> float:
    phase = phase_time(time, PERIOD)
    index = bisect_right(_EJECTING_KNOTS, phase, key=lambda row: row[0])
    left, right = _EJECTING_KNOTS[index - 1], _EJECTING_KNOTS[index]
    weight = (phase - left[0]) / (right[0] - left[0])
    return min(1.0, ((1 - weight) * left[1] + weight * right[1]) / (E_MAX * MMHG / ML))


_EJECTING_KNOTS = elastance_knots(ejecting=True)


def _capture(
    solver: ElasticNetworkSolver,
    profiles: list[dict[str, VesselPhaseProfile]],
    end: float,
    frame: NetworkSnapshot,
    *,
    progress: Callable[[float], None] | None = None,
) -> None:
    if frame.time < end:
        profiles.append(solver.phase_profile(frame))
    if progress is not None:
        progress(frame.time)


def _case_name(width: float, fraction: float) -> str:
    return f'width-{width:g}-coronary-{fraction:g}'


def _compare_meshes(directory: Path, study: Study) -> list[dict[str, object]]:
    widths = sorted(set(study.maximum_cell_widths_m), reverse=True)
    rows = []
    for fraction in study.coronary_fractions:
        for coarse_width, fine_width in pairwise(widths):
            coarse = directory / _case_name(coarse_width, fraction)
            fine = directory / _case_name(fine_width, fraction)
            first, second = _latest_beat(coarse), _latest_beat(fine)
            if first is None or second is None:
                msg = 'both meshes need a complete beat before comparison'
                raise ValueError(msg)
            changes = {
                name: {
                    field: _relative_change(
                        [getattr(value, field) for value in profile.samples],
                        [getattr(value, field) for value in second.result.probes[name].samples],
                    )
                    for field in ('pressure_pa', 'flow_m3_per_s')
                }
                for name, profile in first.result.probes.items()
            }
            coarse_cells, fine_cells = (
                {name: len(cells) for name, cells in beat.snapshot['states'].items()}
                for beat in (first, second)
            )
            rows.append(
                {
                    'coronary_fraction': fraction,
                    'coarse_maximum_cell_width_m': coarse_width,
                    'fine_maximum_cell_width_m': fine_width,
                    'both_periodic': first.converged and second.converged,
                    'coarse_cell_count': sum(coarse_cells.values()),
                    'fine_cell_count': sum(fine_cells.values()),
                    'unchanged_vessels': [
                        name for name in coarse_cells if coarse_cells[name] == fine_cells[name]
                    ],
                    'relative_changes': changes,
                }
            )
    return rows


def _coronary_case(case: NetworkCase, fraction: float) -> NetworkCase:
    vessels = dict(case.solver.vessels)
    for name, scale in CORONARY_VENTRICULAR_SCALES.items():
        drive = CoronaryDrive(CoronaryModulation(fraction, fraction, fraction, scale), _elastance)
        vessels[name] = replace(vessels[name], coronary_drive=drive)
    return replace(case, solver=replace(case.solver, vessels=vessels))


def _beat(profiles: list[dict[str, VesselPhaseProfile]]) -> Beat:
    output = {}
    for name in profiles[0]:
        samples = [phase[name] for phase in profiles]
        rows = [
            (*entry.faces, *(state for cell in entry.cells for state in cell)) for entry in samples
        ]
        output[name] = tuple(
            _Station(
                tuple(state.area for state in states),
                tuple(state.flow for state in states),
                tuple(pressures),
            )
            for states, pressures in zip(
                zip(*rows, strict=True),
                zip(*(entry.pressures for entry in samples), strict=True),
                strict=True,
            )
        )
    return output


def _relative_change(previous: Sequence[float], current: Sequence[float]) -> float:
    scale = max(map(abs, (*previous, *current)))
    change = max(abs(a - b) for a, b in zip(previous, current, strict=True))
    return change / scale if scale else 0.0


def _periodicity(previous: Beat, current: Beat) -> dict[str, float]:
    changes = {'pressure': 0.0, 'flow': 0.0}
    for name, stations in current.items():
        for old, new in zip(previous[name], stations, strict=True):
            changes['pressure'] = max(
                changes['pressure'], _relative_change(old.pressure, new.pressure)
            )
            changes['flow'] = max(changes['flow'], _relative_change(old.flow, new.flow))
    return changes


def _harmonics(
    station: _Station, wall: ReymondElasticWallLaw, factors: tuple[float, ...], study: Study
) -> tuple[float, tuple[WomersleySample, ...]]:
    # Mean wall history enters the area additively. Subtract the instantaneous
    # elastic component from each sample to recover that mean history.
    reference = wall.reference_area
    creep = fmean(
        area - reference - factor * (wall.area(pressure) - reference)
        for area, pressure, factor in zip(station.area, station.pressure, factors, strict=True)
    )
    mean_area = (
        reference + fmean(factors) * (wall.area(fmean(station.pressure)) - reference) + creep
    )
    radius = sqrt(mean_area / pi)
    return radius, periodic_wall_forcing(
        station.flow,
        period=PERIOD,
        radius=radius,
        density=DENSITY,
        viscosity=VISCOSITY,
        harmonics=study.harmonics,
    )


def _forcing(case: NetworkCase, beat: Beat, study: Study) -> dict[str, WomersleyForcing]:
    forcing = {}
    for name, stations in beat.items():
        vessel = case.solver.vessels[name]
        operator = vessel.operator
        grid = operator.grid
        face_count = grid.cell_count + 1
        positions = (
            *grid.face_positions,
            *(
                position
                for centre in grid.cell_centres
                for position in gauss_positions(centre, grid.cell_width)
            ),
        )
        drive = vessel.coronary_drive
        factors = tuple(
            drive.distensibility(1.0, PERIOD * phase / study.phase_intervals) if drive else 1.0
            for phase in range(study.phase_intervals)
        )
        momentum = []
        gauss_force = []
        for index, (station, position) in enumerate(zip(stations, positions, strict=True)):
            wall = (
                operator.wall
                if isinstance(operator, ElasticFiniteVolume)
                else operator.wall_at(position)
            )
            if not isinstance(wall, ReymondElasticWallLaw):
                msg = 'Reymond forcing requires a Reymond wall at each station'
                raise TypeError(msg)
            radius, harmonics = _harmonics(station, wall, factors, study)
            if index < face_count:
                momentum.append(
                    tuple(
                        mode.momentum_flux_m4_per_s2 - flow * flow / area
                        for mode, flow, area in zip(
                            harmonics, station.flow, station.area, strict=True
                        )
                    )
                )
            else:
                shear = tuple(2 * pi * radius * mode.shear_pa / DENSITY for mode in harmonics)
                friction = vessel.friction
                if friction is not None:
                    shear = tuple(
                        force - friction.momentum_source(VesselState(area, flow), density=DENSITY)
                        for force, area, flow in zip(shear, station.area, station.flow, strict=True)
                    )
                gauss_force.append(shear)
        cell_force = tuple(
            tuple((lo + hi) / 2 for lo, hi in zip(left, right, strict=True))
            for left, right in zip(gauss_force[::2], gauss_force[1::2], strict=True)
        )
        forcing[name] = WomersleyForcing(
            PERIOD, 0.0, tuple(momentum), cell_force, add_current_drag=vessel.friction is not None
        )
    return forcing


def _parabolic_forcing(case: NetworkCase, beat: Beat) -> dict[str, WomersleyForcing]:
    """Restore the parabolic momentum flux when successive beats agree."""
    forcing = {}
    for name, vessel in case.solver.vessels.items():
        size = vessel.operator.grid.cell_count
        periodic_faces = beat[name][: size + 1]
        momentum = tuple(
            tuple(
                flow * flow / (3 * area)
                for area, flow in zip(station.area, station.flow, strict=True)
            )
            for station in periodic_faces
        )
        zero = (0.0,) * len(momentum[0])
        forcing[name] = WomersleyForcing(
            PERIOD, 0.0, momentum, (zero,) * size, add_current_drag=True
        )
    return forcing


def _checkpoint(snapshot: NetworkSnapshot) -> dict[str, object]:
    return {
        'time': snapshot.time,
        'states': {
            name: [asdict(cell) for cell in cells] for name, cells in snapshot.states.items()
        },
        'capacitor_pressures': dict(snapshot.capacitor_pressures),
        'ventricular_states': {
            name: asdict(state) for name, state in snapshot.ventricular_states.items()
        },
        'wall_histories': {
            name: [state.areas for state in histories]
            for name, histories in snapshot.wall_histories.items()
        },
    }


def _restore(data: dict) -> NetworkSnapshot:
    return NetworkSnapshot(
        data['time'],
        {
            name: tuple(VesselState(**cell) for cell in cells)
            for name, cells in data['states'].items()
        },
        data['capacitor_pressures'],
        {
            name: VentricularInletState(
                state['volume'], ValveState(**state['mitral']), ValveState(**state['aortic'])
            )
            for name, state in data['ventricular_states'].items()
        },
        {
            name: tuple(HolensteinHistory(tuple(values)) for values in histories)
            for name, histories in data['wall_histories'].items()
        },
    )


def _volume_residual(result: CaseResult, beat: int) -> float:
    conservation = result.conservation.network
    if conservation is None:
        msg = 'Reymond network requires a complete volume budget'
        raise ValueError(msg)
    tolerance = max(1e-14, 1e-8 * abs(conservation.outflow_m3))
    if abs(conservation.residual_m3) > tolerance:
        msg = f'Reymond volume residual exceeds tolerance after beat {beat}'
        raise ValueError(msg)
    return conservation.residual_m3


def _prepare_case(
    directory: Path, study: Study, width: float, fraction: float
) -> tuple[NetworkCase, str]:
    case_path = directory / 'case.json'
    if (directory / 'checkpoint.json').exists() or (
        case_path.exists() and not (directory / 'manifest.json').exists()
    ):
        msg = f'{directory} contains an earlier run without a restart manifest'
        raise ValueError(msg)
    document = case_document(
        duration=PERIOD,
        maximum_cell_width=width,
        cfl=study.cfl,
        wall_memory=not study.parabolic_control,
    )
    identity = _identity(document, study, fraction)
    fingerprint = sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    manifest_path = directory / 'manifest.json'
    manifest = {'schema_version': 1, 'fingerprint': fingerprint, 'inputs': identity}
    _write(manifest_path, manifest, create_only=True)
    if json.loads(manifest_path.read_text(encoding='utf-8')) != manifest:
        msg = f'{directory} contains a different Reymond run'
        raise ValueError(msg)
    _write(case_path, document, create_only=True)
    if document != json.loads(case_path.read_text(encoding='utf-8')):
        msg = f'{case_path} does not match the saved manifest'
        raise ValueError(msg)
    case = load_case(case_path)
    return (case if study.parabolic_control else _coronary_case(case, fraction)), fingerprint


def _advance_beat(
    base: NetworkCase,
    previous: CompletedBeat | None,
    study: Study,
    fingerprint: str,
    *,
    progress: Callable[[float], None] | None = None,
) -> CompletedBeat:
    number = previous.number + 1 if previous else 1
    snapshot = _restore(previous.snapshot) if previous else base.initial
    phase = previous.phase_profiles if previous else {}
    if previous is None:
        forcing = {}
    elif study.parabolic_control:
        forcing = _parabolic_forcing(base, phase)
    else:
        forcing = _forcing(base, phase, study)
    vessels = {
        name: replace(vessel, pulsatile_forcing=forcing.get(name))
        for name, vessel in base.solver.vessels.items()
    }
    solver = replace(base.solver, vessels=vessels)
    case = replace(base, initial=snapshot, end_time=number * PERIOD, solver=solver)
    profiles = []

    result, snapshot = record_case_with_state(
        case,
        sample_intervals=study.phase_intervals,
        on_phase=partial(_capture, solver, profiles, case.end_time, progress=progress),
    )
    current = _beat(profiles)
    change = _periodicity(phase, current) if previous else None
    converged = bool(
        number >= FULL_FORCE_MINIMUM_BEATS
        and change
        and max(change.values()) <= study.periodicity_tolerance
    )
    return CompletedBeat(
        schema_version=1,
        fingerprint=fingerprint,
        number=number,
        converged=converged,
        periodicity=change,
        volume_residual_m3=_volume_residual(result, number),
        result=result,
        snapshot=_checkpoint(snapshot),
        phase_profiles=current,
    )


def run_case(directory: Path, study: Study, width: float, fraction: float) -> dict[str, object]:
    """Advance and publish complete beats from the saved numerical state."""
    base, fingerprint = _prepare_case(directory, study, width, fraction)
    beat = _latest_beat(directory)
    if beat is not None:
        if beat.fingerprint != fingerprint:
            msg = f'{directory} checkpoint does not match the saved manifest'
            raise ValueError(msg)
        if beat.number > study.maximum_beats:
            msg = f'{directory} already contains more beats than the requested budget'
            raise ValueError(msg)
        _publish_report(directory, beat)
    for number in range(beat.number + 1 if beat else 1, study.maximum_beats + 1):
        if beat is not None and beat.converged:
            break
        sys.stdout.write(f'{directory.name}, starting beat {number} of {study.maximum_beats}\n')
        sys.stdout.flush()
        completed = _advance_beat(base, beat, study, fingerprint)
        path = directory / 'beats' / f'beat-{number:08d}.json'
        _write(path, completed.model_dump(mode='json'), create_only=True)
        beat = _read_beat(path)
        if beat.fingerprint != fingerprint or beat.number != number:
            msg = f'{path} does not match the expected checkpoint'
            raise ValueError(msg)
        _publish_report(directory, beat)
        sys.stdout.write(
            f'{directory.name}, beat {number}, {beat.result.accepted_steps} steps, '
            f'periodicity {beat.periodicity}\n'
        )
        sys.stdout.flush()
    if beat is None:
        msg = f'{directory} has no completed beats'
        raise ValueError(msg)
    return {
        'controls': study.model_dump(),
        'maximum_cell_width_m': width,
        'coronary_fraction': fraction,
        'beats': beat.number,
        'converged': beat.converged,
        'periodicity': beat.periodicity,
        'volume_residual_m3': beat.volume_residual_m3,
        'comparison': f'reports/beat-{beat.number:08d}/comparison.json',
    }


def main() -> None:
    """Run all configured mesh and coronary sensitivity cases."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=ASSETS / 'study.json')
    parser.add_argument('--output', type=Path, default=Path('build/reymond-study-v2'))
    parser.add_argument('--parabolic-control', action='store_true')
    args = parser.parse_args()
    settings = json.loads(args.config.read_text(encoding='utf-8'))
    if args.parabolic_control:
        settings.update(parabolic_control=True, coronary_fractions=[0.0])
    study = Study.model_validate(settings)
    summaries = [
        run_case(args.output / _case_name(width, fraction), study, width, fraction)
        for width in study.maximum_cell_widths_m
        for fraction in study.coronary_fractions
    ]
    _write(
        args.output / 'summary.json',
        {'cases': summaries, 'mesh_comparisons': _compare_meshes(args.output, study)},
    )


if __name__ == '__main__':
    main()

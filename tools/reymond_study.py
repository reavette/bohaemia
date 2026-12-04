# ruff: noqa: INP001
"""Run the periodic Reymond reconstruction and generate its reference comparison."""

import json
import sys
from argparse import ArgumentParser
from bisect import bisect_right
from dataclasses import asdict, replace
from functools import partial
from itertools import pairwise
from math import pi, sqrt
from pathlib import Path
from statistics import fmean
from tempfile import NamedTemporaryFile
from typing import TYPE_CHECKING, Annotated, NamedTuple

from pydantic import Field, model_validator

from bohaemia.boundary_conditions import VentricularInletState
from bohaemia.case import load_case
from bohaemia.case._json import StrictDocument
from bohaemia.case.results import record_case_with_state
from bohaemia.discretisation import ElasticFiniteVolume
from bohaemia.discretisation._quadratic import gauss_positions
from bohaemia.heart.reymond import CoronaryDrive, CoronaryModulation
from bohaemia.heart.valves import ValveState
from bohaemia.network import NetworkSnapshot
from bohaemia.vessel import VesselState
from bohaemia.vessel.reymond import HolensteinHistory
from bohaemia.vessel.wall import ReymondElasticWallLaw
from bohaemia.vessel.womersley import WomersleyForcing, periodic_wall_forcing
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
    from collections.abc import Sequence

    from bohaemia.case import NetworkCase
    from bohaemia.case.results import CaseResult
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

    @model_validator(mode='after')
    def check_phase_grid(self) -> Study:
        """Require a power-of-two phase grid and harmonics below Nyquist."""
        count = self.phase_intervals
        if count & (count - 1) or self.harmonics >= count // 2:
            msg = 'phase_intervals must be a power of two with harmonics below Nyquist'
            raise ValueError(msg)
        return self


class _Station(NamedTuple):
    area: tuple[float, ...]
    flow: tuple[float, ...]
    pressure: tuple[float, ...]


type Beat = dict[str, tuple[_Station, ...]]


def _write(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(mode='w', dir=path.parent, encoding='utf-8', delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(value, stream, allow_nan=False, separators=(',', ':'))
            stream.write('\n')
            stream.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def _elastance(time: float) -> float:
    phase = time % PERIOD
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
) -> None:
    if frame.time < end:
        profiles.append(solver.phase_profile(frame))


def _case_name(width: float, fraction: float) -> str:
    return f'width-{width:g}-coronary-{fraction:g}'


def _compare_meshes(directory: Path, study: Study) -> list[dict[str, object]]:
    widths = sorted(set(study.maximum_cell_widths_m), reverse=True)
    rows = []
    for fraction in study.coronary_fractions:
        for coarse_width, fine_width in pairwise(widths):
            coarse = directory / _case_name(coarse_width, fraction)
            fine = directory / _case_name(fine_width, fraction)
            first, second = [
                json.loads((path / 'beat.json').read_text(encoding='utf-8'))
                for path in (coarse, fine)
            ]
            changes = {
                name: {
                    field: _relative_change(
                        [value[field] for value in profile['samples']],
                        [value[field] for value in second['probes'][name]['samples']],
                    )
                    for field in ('pressure_pa', 'flow_m3_per_s')
                }
                for name, profile in first['probes'].items()
            }
            converged = all(
                json.loads((path / 'comparison.json').read_text(encoding='utf-8'))['converged']
                for path in (coarse, fine)
            )
            rows.append(
                {
                    'coronary_fraction': fraction,
                    'coarse_maximum_cell_width_m': coarse_width,
                    'fine_maximum_cell_width_m': fine_width,
                    'both_periodic': converged,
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
                gauss_force.append(
                    tuple(2 * pi * radius * mode.shear_pa / DENSITY for mode in harmonics)
                )
        cell_force = tuple(
            tuple((lo + hi) / 2 for lo, hi in zip(left, right, strict=True))
            for left, right in zip(gauss_force[::2], gauss_force[1::2], strict=True)
        )
        forcing[name] = WomersleyForcing(PERIOD, 0.0, tuple(momentum), cell_force)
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


def run_case(directory: Path, study: Study, width: float, fraction: float) -> dict[str, object]:
    """Advance whole beats to periodicity, preserving the previous phase profiles."""
    case_path = directory / 'case.json'
    checkpoint_path = directory / 'checkpoint.json'
    document = case_document(
        duration=PERIOD, maximum_cell_width=width, cfl=study.cfl, wall_memory=True
    )
    if checkpoint_path.exists() and json.loads(case_path.read_text(encoding='utf-8')) != document:
        msg = f'{checkpoint_path} refers to a different arterial case'
        raise ValueError(msg)
    _write(case_path, document)
    base = _coronary_case(load_case(case_path), fraction)
    recipe = {
        'controls': study.model_dump(),
        'maximum_cell_width_m': width,
        'coronary_fraction': fraction,
    }
    previous: Beat = {}
    snapshot = base.initial
    completed = 0
    if checkpoint_path.exists():
        checkpoint = json.loads(checkpoint_path.read_text(encoding='utf-8'))
        if checkpoint['recipe'] != recipe:
            msg = f'{checkpoint_path} refers to different study inputs'
            raise ValueError(msg)
        completed = checkpoint['beat']
        previous = {
            name: tuple(_Station(*map(tuple, row)) for row in rows)
            for name, rows in checkpoint['phase_profiles'].items()
        }
        snapshot = _restore(checkpoint['snapshot'])
        if checkpoint['summary']['converged'] or completed == study.maximum_beats:
            return checkpoint['summary']
    summary = {}
    for number in range(completed + 1, study.maximum_beats + 1):
        sys.stdout.write(f'{directory.name}, starting beat {number} of {study.maximum_beats}\n')
        sys.stdout.flush()
        forcing = _forcing(base, previous, study) if previous else {}
        vessels = {
            name: replace(vessel, pulsatile_forcing=forcing.get(name))
            for name, vessel in base.solver.vessels.items()
        }
        solver = replace(base.solver, vessels=vessels)
        start = snapshot.time
        case = replace(base, initial=snapshot, end_time=start + PERIOD, solver=solver)
        profiles = []

        result, snapshot = record_case_with_state(
            case,
            sample_intervals=study.phase_intervals,
            on_phase=partial(_capture, solver, profiles, case.end_time),
        )
        current = _beat(profiles)
        change = _periodicity(previous, current) if previous else None
        converged = bool(
            number >= FULL_FORCE_MINIMUM_BEATS
            and change
            and max(change.values()) <= study.periodicity_tolerance
        )
        summary = {
            **recipe,
            'beats': number,
            'converged': converged,
            'periodicity': change,
            'volume_residual_m3': _volume_residual(result, number),
        }
        _write(directory / 'beat.json', result.model_dump())
        _write(directory / 'comparison.json', compare(directory, result, periodic=converged))
        _write(
            checkpoint_path,
            {
                'recipe': recipe,
                'beat': number,
                'summary': summary,
                'snapshot': _checkpoint(snapshot),
                'phase_profiles': current,
            },
        )
        sys.stdout.write(
            f'{directory.name}, beat {number}, {result.accepted_steps} steps, '
            f'periodicity {change}\n'
        )
        sys.stdout.flush()
        if converged:
            break
        previous = current
    return summary


def main() -> None:
    """Run all configured mesh and coronary sensitivity cases."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--config', type=Path, default=ASSETS / 'study.json')
    parser.add_argument('--output', type=Path, default=Path('build/reymond-study'))
    args = parser.parse_args()
    study = Study.model_validate_json(args.config.read_text(encoding='utf-8'))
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

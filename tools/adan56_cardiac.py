# ruff: noqa: INP001
"""Run the same ventricular inlet against two arterial loads."""

import json
import os
import platform
from argparse import ArgumentParser
from collections import deque
from contextlib import suppress
from dataclasses import asdict, replace
from hashlib import sha256
from math import sqrt
from pathlib import Path
from statistics import mean
from sys import stdout
from tempfile import NamedTemporaryFile
from time import perf_counter
from typing import TYPE_CHECKING, Literal

import pydantic
from pydantic import Field

from bohaemia.boundary_conditions import VentricularInletState
from bohaemia.case import NetworkCase, load_case
from bohaemia.case._json import StrictDocument, read_document
from bohaemia.case.results import CaseResult, _Recorder
from bohaemia.heart import ValveState
from bohaemia.network import NetworkSnapshot
from bohaemia.vessel import VesselState
from tools import adan56_benchmark
from tools.cardiac_benchmark import ASSETS, ML, MMHG, ROOT, _crossings, make_benchmark, read_inputs

if TYPE_CHECKING:
    from collections.abc import Sequence

    from tools._cardiac_inputs import CardiacInputs


class Recipe(StrictDocument):
    """Numerical and acceptance settings for the coupled-load study."""

    maximum_cell_width_m: float = Field(gt=0)
    cfl: float = Field(gt=0, le=1)
    accuracy_order: Literal[3]
    maximum_settling_beats: int = Field(ge=2)
    sample_intervals: int = Field(ge=20)
    target_net_volume_ml: float = Field(gt=0)
    target_tolerance_ml: float = Field(gt=0)
    pressure_rms_limit_pa: float = Field(gt=0)
    flow_rms_limit_ml_per_s: float = Field(gt=0)
    conservation_limit_m3: float = Field(gt=0)


def _write(path: Path, value: object, *, create_only: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(
        mode='w', dir=path.parent, prefix=f'.{path.name}.', delete=False
    ) as file:
        temporary = Path(file.name)
        try:
            file.write(json.dumps(value, allow_nan=False, separators=(',', ':')) + '\n')
            file.close()
            if create_only:
                with suppress(FileExistsError):
                    os.link(temporary, path)
            else:
                temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def _checkpoint(snapshot: NetworkSnapshot) -> dict[str, object]:
    return {
        'time': snapshot.time,
        'states': {
            name: [asdict(cell) for cell in cells] for name, cells in snapshot.states.items()
        },
        'capacitor_pressures': dict(snapshot.capacitor_pressures),
        'ventricle': asdict(snapshot.ventricular_states[ROOT]),
    }


def _restore(data: dict) -> NetworkSnapshot:
    chamber = data['ventricle']
    return NetworkSnapshot(
        data['time'],
        {
            name: tuple(VesselState(**cell) for cell in cells)
            for name, cells in data['states'].items()
        },
        data['capacitor_pressures'],
        {
            ROOT: VentricularInletState(
                chamber['volume'], ValveState(**chamber['mitral']), ValveState(**chamber['aortic'])
            )
        },
    )


def make_case(
    settings: CardiacInputs, name: str, recipe: Recipe, network: NetworkCase | None
) -> NetworkCase:
    """Use the same cardiac model and fluid density in both arterial cases."""
    settings = settings.model_copy(
        update={
            'arteries': settings.arteries.model_copy(
                update={'density_kg_per_m3': adan56_benchmark.DENSITY}
            ),
        }
    )
    tube = make_benchmark(settings, name, recipe.cfl, accuracy_order=recipe.accuracy_order)
    if network is None:
        return NetworkCase(tube.solver, tube.initial_state, tube.period, {})
    nodes = dict(network.solver.nodes)
    nodes[ROOT] = tube.inlet
    vessels = {
        name: replace(vessel, inlet=ROOT) if vessel.inlet == '0' else vessel
        for name, vessel in network.solver.vessels.items()
    }
    del nodes['0']
    solver = replace(network.solver, nodes=nodes, vessels=vessels)
    initial = replace(network.initial, ventricular_states=tube.initial_state.ventricular_states)
    return replace(network, solver=solver, initial=initial, end_time=tube.period)


def _record(
    case: NetworkCase, initial: NetworkSnapshot, end: float, intervals: int
) -> tuple[CaseResult, NetworkSnapshot]:
    case = replace(case, initial=initial, end_time=end)
    span = end - initial.time
    times = [initial.time + span * i / intervals for i in range(intervals)] + [end]
    recorder = _Recorder(case, times)
    final = deque(case.solve(time_stops=times[1:-1], on_step=recorder.accept), maxlen=1)[0]
    return recorder.finish(final), final


def _validate(result: CaseResult, recipe: Recipe) -> None:
    budget = result.conservation
    if budget.network is None:
        msg = 'The coupled run did not record a whole-network volume balance'
        raise RuntimeError(msg)
    residual = max(
        map(
            abs,
            [
                budget.arteries.residual_m3,
                budget.network.residual_m3,
                *(row.residual_m3 for row in budget.ventricles.values()),
                *(row.residual_m3 for row in budget.vessels.values()),
                *(row.residual_m3 for row in budget.windkessels.values()),
                *budget.junction_residual_m3.values(),
            ],
        )
    )
    if residual > recipe.conservation_limit_m3:
        msg = f'Volume balance residual {residual:.3g} m³ exceeds the study limit'
        raise RuntimeError(msg)


def _rms(left: Sequence[float], right: Sequence[float]) -> float:
    return sqrt(mean((a - b) ** 2 for a, b in zip(left, right, strict=True)))


def _periodic(
    previous: CaseResult, current: CaseResult, settings: CardiacInputs, recipe: Recipe
) -> bool:
    first, last = current.ventricles[ROOT].samples[0], current.ventricles[ROOT].samples[-1]
    residuals = {
        'lv_volume_ml': abs(last.volume_m3 - first.volume_m3) / ML,
        'capacitor_pressure_pa': max(
            abs(rows[-1].capacitor_pressure_pa - rows[0].capacitor_pressure_pa)
            for rows in current.windkessels.values()
        ),
        'aortic_opening': abs(last.aortic_opening - first.aortic_opening),
        'mitral_opening': abs(last.mitral_opening - first.mitral_opening),
        'aortic_valve_flow_ml_per_s': abs(last.aortic_flow_m3_per_s - first.aortic_flow_m3_per_s)
        / ML,
        'mitral_valve_flow_ml_per_s': abs(last.mitral_flow_m3_per_s - first.mitral_flow_m3_per_s)
        / ML,
    }
    if any(value > settings.periodicity_limits[key] for key, value in residuals.items()):
        return False
    for name, probe in current.probes.items():
        old = previous.probes[name].samples
        new = probe.samples
        if (
            _rms([s.pressure_pa for s in old], [s.pressure_pa for s in new])
            > recipe.pressure_rms_limit_pa
        ):
            return False
        if (
            _rms([s.flow_m3_per_s / ML for s in old], [s.flow_m3_per_s / ML for s in new])
            > recipe.flow_rms_limit_ml_per_s
        ):
            return False
    return True


def _cached_beat(
    path: Path, case: NetworkCase, initial: NetworkSnapshot, end: float, recipe: Recipe
) -> tuple[CaseResult, NetworkSnapshot]:
    if path.exists():
        data = json.loads(path.read_text())
        return CaseResult.model_validate(data['result']), _restore(data['checkpoint'])
    start = perf_counter()
    result, final = _record(case, initial, end, recipe.sample_intervals)
    _validate(result, recipe)
    _write(path, {'result': result.model_dump(), 'checkpoint': _checkpoint(final)})
    stdout.write(
        f'{path.parent.name}/{path.stem} · {result.accepted_steps} steps '
        f'· {perf_counter() - start:.1f} s\n'
    )
    return result, final


def _settle(
    folder: Path, case: NetworkCase, settings: CardiacInputs, recipe: Recipe
) -> tuple[CaseResult, NetworkSnapshot, NetworkSnapshot]:
    period = case.end_time
    initial = case.initial
    previous = None
    for beat in range(1, recipe.maximum_settling_beats + 1):
        result, final = _cached_beat(
            folder / f'beat-{beat:02}.json', case, initial, beat * period, recipe
        )
        if previous is not None and _periodic(previous, result, settings, recipe):
            return result, initial, final
        previous, initial = result, final
    msg = f'{folder} did not reach periodicity within {recipe.maximum_settling_beats} beats'
    raise RuntimeError(msg)


def _net(result: CaseResult) -> float:
    return result.conservation.ventricles[ROOT].outflow_m3 / ML


def _metrics(result: CaseResult, threshold: float) -> dict[str, float]:
    trace = result.ventricles[ROOT].samples
    times = result.time_s
    volume = [s.volume_m3 / ML for s in trace]
    pressure = [s.pressure_pa / MMHG for s in trace]
    flow = [s.aortic_flow_m3_per_s / ML for s in trace]
    crossings = _crossings(times, flow, threshold)
    onset, end = crossings[0], crossings[-1]
    return {
        'end_diastolic_volume_ml': max(volume),
        'end_diastolic_pressure_mmhg': pressure[volume.index(max(volume))],
        'stroke_volume_ml': max(volume) - min(volume),
        'net_aortic_volume_ml': _net(result),
        'ejection_duration_ms': (end - onset) * 1000,
        'peak_aortic_flow_ml_per_s': max(flow),
        'peak_lv_pressure_mmhg': max(pressure),
        'peak_aortic_flow_after_ejection_ms': (times[flow.index(max(flow))] - onset) * 1000,
        'peak_lv_pressure_after_ejection_ms': (times[pressure.index(max(pressure))] - onset) * 1000,
    }


def _compare(
    folder: Path, case: NetworkCase, settings: CardiacInputs, recipe: Recipe
) -> tuple[dict, NetworkSnapshot]:
    result, initial, final = _settle(folder, case, settings, recipe)
    replay_case = replace(case, solver=replace(case.solver, cfl=recipe.cfl / 2))
    replay, _ = _cached_beat(folder / 'half-cfl.json', replay_case, initial, final.time, recipe)
    threshold = settings.protocol.ejection_threshold_ml_per_s
    baseline, refined = _metrics(result, threshold), _metrics(replay, threshold)
    left, right = (r.ventricles[ROOT].samples for r in (result, replay))
    changes = {
        'aortic_flow_rms_ml_per_s': _rms(
            [s.aortic_flow_m3_per_s / ML for s in left],
            [s.aortic_flow_m3_per_s / ML for s in right],
        ),
        'lv_volume_rms_ml': _rms(
            [s.volume_m3 / ML for s in left], [s.volume_m3 / ML for s in right]
        ),
        'lv_pressure_rms_mmhg': _rms(
            [s.pressure_pa / MMHG for s in left], [s.pressure_pa / MMHG for s in right]
        ),
        **{
            key: abs(refined[key] - baseline[key])
            for key in ('net_aortic_volume_ml', 'stroke_volume_ml', 'ejection_duration_ms')
        },
    }
    return {
        'metrics': baseline,
        'half_cfl_absolute_changes': changes,
        'timestep_limits_met': all(
            value <= settings.refinement_limits[key] for key, value in changes.items()
        ),
        'trace_file': str(folder / f'beat-{round(final.time / case.end_time):02}.json'),
    }, final


def _calibrate(  # noqa: PLR0913
    output: Path,
    network: NetworkCase,
    settings: CardiacInputs,
    name: str,
    recipe: Recipe,
    baseline: tuple[float, NetworkSnapshot],
) -> tuple[float, NetworkCase, Path]:
    first_volume, initial = baseline
    row = settings.cases[name]
    target = recipe.target_net_volume_ml
    pressure = row.atrial_pressure_pa
    history = [(pressure, first_volume)]
    # Start with a moderate pressure change, then use the measured flow response.
    pressure += 100 if first_volume < target else -100
    for attempt in range(1, 9):
        inlet = row.model_copy(update={'atrial_pressure_pa': pressure})
        changed = settings.model_copy(update={'cases': {**settings.cases, name: inlet}})
        case = make_case(changed, name, recipe, network)
        case = replace(case, initial=replace(initial, time=0))
        folder = output / f'calibration-{attempt:02}'
        result, _, initial = _settle(folder, case, settings, recipe)
        volume = _net(result)
        stdout.write(f'{name} · {pressure:.2f} Pa atrial pressure · {volume:.3f} mL net flow\n')
        if abs(volume - target) <= recipe.target_tolerance_ml:
            return pressure, case, folder
        last_pressure, last_volume = history[-1]
        history.append((pressure, volume))
        below = [point for point in history if point[1] < target]
        above = [point for point in history if point[1] > target]
        if below and above:
            lower = max(below, key=lambda point: point[1])
            upper = min(above, key=lambda point: point[1])
            pressure = mean((lower[0], upper[0]))
        elif abs(volume - last_volume) > recipe.target_tolerance_ml / 50:
            change = (target - volume) * (pressure - last_pressure) / (volume - last_volume)
            pressure += max(-300, min(300, change))
        else:
            pressure += 100 if volume < target else -100
        pressure = max(100, pressure)
    msg = f'{name} did not reach the target net volume after eight calibration trials'
    raise RuntimeError(msg)


def run(output: Path, recipe_path: Path, selected: Sequence[str]) -> None:
    """Advance the chosen contractility cases and save study outputs."""
    recipe = read_document(Recipe, recipe_path)
    output.mkdir(parents=True, exist_ok=True)
    source_root = ASSETS.parent
    sources = sorted((source_root / 'src' / 'bohaemia').rglob('*.py'))
    sources.extend(
        [
            recipe_path,
            Path(__file__),
            Path(adan56_benchmark.__file__),
            ASSETS / 'cardiac-benchmark.json',
            *sorted(adan56_benchmark.SOURCE.glob('*.txt')),
            source_root / 'tools' / 'cardiac_benchmark.py',
        ]
    )
    manifest = {
        'python': platform.python_version(),
        'pydantic': pydantic.__version__,
        'sources': {str(path.resolve()): sha256(path.read_bytes()).hexdigest() for path in sources},
    }
    manifest_path = output / 'manifest.json'
    _write(manifest_path, manifest, create_only=True)
    if json.loads(manifest_path.read_text()) != manifest:
        msg = f'{output} contains checkpoints for other inputs or a different solver'
        raise RuntimeError(msg)
    settings = read_inputs()
    network_path = output / 'adan56-base.json'
    _write(
        network_path,
        adan56_benchmark.case_document(
            maximum_cell_width_m=recipe.maximum_cell_width_m,
            cfl=recipe.cfl,
            duration_s=60 / settings.heart_rate_bpm,
            accuracy_order=recipe.accuracy_order,
        ),
    )
    network = load_case(network_path)
    for name in selected or settings.cases:
        name_folder = output / name
        tube_case = make_case(settings, name, recipe, None)
        tube, _ = _compare(name_folder / 'tube', tube_case, settings, recipe)
        _write(name_folder / 'tube.json', tube)
        network_case = make_case(settings, name, recipe, network)
        adan56, final = _compare(name_folder / 'adan56', network_case, settings, recipe)
        _write(name_folder / 'adan56.json', adan56)
        volume = adan56['metrics']['net_aortic_volume_ml']
        calibrated = None
        if abs(volume - recipe.target_net_volume_ml) > recipe.target_tolerance_ml:
            pressure, case, folder = _calibrate(
                name_folder, network, settings, name, recipe, (volume, final)
            )
            calibrated, _ = _compare(folder, case, settings, recipe)
            calibrated['atrial_pressure_pa'] = pressure
        report = {
            'atrial_pressure_pa': settings.cases[name].atrial_pressure_pa,
            'published': settings.cases[name].published.model_dump(),
            'tube': tube,
            'adan56': adan56,
            'adan56_at_target_output': calibrated,
        }
        _write(name_folder / 'comparison.json', report)


def main() -> None:
    """Run the complete study from a single Task command."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('build/adan56-cardiac'))
    parser.add_argument('--recipe', type=Path, default=ASSETS / 'adan56' / 'cardiac-study.json')
    parser.add_argument('--case', action='append', choices=tuple(read_inputs().cases), default=[])
    args = parser.parse_args()
    run(args.output, args.recipe, args.case)


if __name__ == '__main__':
    main()

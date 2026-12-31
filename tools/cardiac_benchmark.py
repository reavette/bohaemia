# ruff: noqa: INP001
"""Generate the cardiac benchmark and its single-beat restart fixtures."""

import json
from argparse import ArgumentParser
from bisect import bisect_right
from cmath import exp
from collections import deque
from dataclasses import asdict, dataclass
from itertools import pairwise
from math import fsum, pi, sqrt
from pathlib import Path
from statistics import mean
from sys import stdout
from time import perf_counter
from typing import TYPE_CHECKING

from bohaemia.boundary_conditions import (
    VentricularInlet,
    VentricularInletState,
    WindkesselOutlet,
    prescribed_inlet_state,
)
from bohaemia.case._json import read_document
from bohaemia.discretisation import ElasticFiniteVolume, UniformGrid
from bohaemia.heart import DoubleHillActivation, LeftVentricle, MynardValve, ValveState
from bohaemia.network import ElasticNetworkSolver, NetworkSnapshot, NetworkVessel
from bohaemia.vessel import ExponentialWaveSpeedWallLaw, VesselEnd, VesselState
from tools._cardiac_inputs import CardiacInputs, CardiacTraces

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Sequence
    from typing import Literal

    from bohaemia.network import NetworkStep
    from tools._cardiac_inputs import Checkpoint, Protocol

ASSETS = Path(__file__).resolve().parents[1] / 'assets'
MMHG = 133.322
ML = 1e-6
ROOT = 'root'
ARTERY = 'aorta'
OUTLET = 'outlet'


def read_inputs() -> CardiacInputs:
    """Read the versioned parameters shared by the benchmark cases."""
    return read_document(CardiacInputs, ASSETS / 'cardiac-benchmark.json')


def read_reference() -> CardiacTraces:
    """Read the recorded benchmark runs and restart states."""
    return read_document(CardiacTraces, ASSETS / 'cardiac-benchmark-traces.json')


@dataclass(frozen=True)
class Benchmark:
    """A coupled ventricle, uniform artery and three-element outlet."""

    solver: ElasticNetworkSolver
    inlet: VentricularInlet
    wall: ExponentialWaveSpeedWallLaw
    period: float
    initial_state: NetworkSnapshot

    def solve(
        self,
        initial: NetworkSnapshot,
        end_time: float,
        *,
        time_stops: Sequence[float] = (),
        on_step: Callable[[NetworkStep], None] | None = None,
    ) -> Iterator[NetworkSnapshot]:
        """Start the checkpoint at phase zero and advance to the specified time."""
        return self.solver.solve(
            initial.states,
            end_time=end_time,
            initial_capacitor_pressures=initial.capacitor_pressures,
            initial_ventricular_states=initial.ventricular_states,
            time_stops=time_stops,
            on_step=on_step,
        )


def make_benchmark(
    settings: CardiacInputs,
    name: str,
    cfl: float,
    *,
    accuracy_order: Literal[1, 3] = 1,
    wall_gamma: float | None = None,
) -> Benchmark:
    """Convert the published inputs to SI and build one benchmark case."""
    case = settings.cases[name]
    chamber, activation = settings.ventricle, settings.activation
    arteries, valves = settings.arteries, settings.valves
    period = 60 / settings.heart_rate_bpm

    wave_speed = arteries.reference_wave_speed_m_per_s
    density = arteries.density_kg_per_m3
    impedance = arteries.characteristic_impedance_mmhg_s_per_ml * MMHG / ML
    compliance = arteries.arterial_compliance_ml_per_mmhg * ML / MMHG
    area = density * wave_speed / impedance
    grid = UniformGrid(compliance * impedance * wave_speed, arteries.cells)
    wall = ExponentialWaveSpeedWallLaw(
        area,
        arteries.reference_pressure_pa,
        wave_speed,
        density,
        alpha=arteries.wall_alpha,
        gamma=arteries.wall_gamma_pa_s_per_m if wall_gamma is None else wall_gamma,
    )
    outlet = WindkesselOutlet(
        proximal_resistance=impedance,
        distal_resistance=arteries.systemic_resistance_mmhg_s_per_ml * MMHG / ML - impedance,
        compliance=arteries.outlet_compliance_ml_per_mmhg * ML / MMHG,
        distal_pressure=arteries.distal_pressure_pa,
    )
    ventricle = LeftVentricle(
        DoubleHillActivation(
            period,
            activation.rise_fraction * period,
            activation.decay_fraction * period,
            activation.rise_exponent,
            activation.decay_exponent,
        ),
        end_systolic_elastance=case.end_systolic_elastance_mmhg_per_ml * MMHG / ML,
        dead_volume=case.systolic_volume_intercept_ml * ML,
        passive_pressure_scale=chamber.passive_pressure_scale_mmhg * MMHG,
        passive_stiffness=chamber.passive_stiffness_per_ml / ML,
    )

    def valve(maximum_area: float) -> MynardValve:
        return MynardValve(
            valves.minimum_area_m2,
            maximum_area,
            valves.effective_length_m,
            density,
            valves.opening_rate_per_pa_s,
            valves.closing_rate_per_pa_s,
        )

    atrial_pressure = case.atrial_pressure_pa
    inlet = VentricularInlet(
        ventricle,
        valve(valves.mitral_maximum_area_m2),
        valve(valves.aortic_maximum_area_m2),
        atrial_pressure=lambda _: atrial_pressure,
    )
    solver = ElasticNetworkSolver(
        {ARTERY: NetworkVessel(ElasticFiniteVolume(grid, wall), ROOT, OUTLET)},
        {ROOT: inlet, OUTLET: outlet},
        cfl=cfl,
        accuracy_order=accuracy_order,
    )
    initial = NetworkSnapshot(
        0,
        {ARTERY: (VesselState(area, 0),) * grid.cell_count},
        {OUTLET: wall.reference_pressure},
        {ROOT: VentricularInletState(case.published.end_diastolic_volume_ml * ML)},
    )
    return Benchmark(solver, inlet, wall, period, initial)


def encode_state(snapshot: NetworkSnapshot) -> dict[str, object]:
    """Write a phase-zero restart with every vessel cell and lumped state in SI."""
    return {
        'time_s': 0,
        'aorta': [asdict(cell) for cell in snapshot.states[ARTERY]],
        'ventricle': asdict(snapshot.ventricular_states[ROOT]),
        'capacitor_pressure_pa': snapshot.capacitor_pressures[OUTLET],
    }


def decode_state(data: Checkpoint) -> NetworkSnapshot:
    """Read a phase-zero restart in SI."""
    ventricle = data.ventricle
    return NetworkSnapshot(
        data.time_s,
        {ARTERY: tuple(VesselState(cell.area, cell.flow) for cell in data.aorta)},
        {OUTLET: data.capacitor_pressure_pa},
        {
            ROOT: VentricularInletState(
                ventricle.volume,
                ValveState(ventricle.mitral.opening, ventricle.mitral.flow),
                ValveState(ventricle.aortic.opening, ventricle.aortic.flow),
            )
        },
    )


def _interpolate(times: Sequence[float], values: Sequence[float], time: float) -> float:
    right = bisect_right(times, time)
    if right == len(times):
        return values[-1]
    left = right - 1
    weight = (time - times[left]) / (times[right] - times[left])
    return values[left] + weight * (values[right] - values[left])


def _crossings(times: Sequence[float], values: Sequence[float], threshold: float) -> list[float]:
    return [
        t0 + (t1 - t0) * (threshold - y0) / (y1 - y0)
        for (t0, y0), (t1, y1) in pairwise(zip(times, values, strict=True))
        if (y0 > threshold) != (y1 > threshold)
    ]


def _impedance(pressure: Sequence[float], flow: Sequence[float]) -> float:
    # The last phase-grid point repeats the phase at the start of the beat.
    intervals = len(pressure) - 1
    magnitudes = []
    for harmonic in range(3, 10):
        weights = [exp(-2j * pi * harmonic * i / intervals) for i in range(intervals)]
        pressure_harmonic = sum(p * w for p, w in zip(pressure[:-1], weights, strict=True))
        flow_harmonic = sum(q * w for q, w in zip(flow[:-1], weights, strict=True))
        magnitudes.append(abs(pressure_harmonic / flow_harmonic))
    return mean(magnitudes)


@dataclass
class Beat:
    """Synchronised waveforms, valve events and cycle summaries for one run."""

    traces: dict[str, list[float]]
    metrics: dict[str, float]
    events_s: dict[str, list[float]]
    periodic_residuals: dict[str, float]
    maximum_timestep_s: float
    conservation: dict[str, float] | None = None


def _beat_balance(model: Benchmark, steps: Sequence[NetworkStep]) -> dict[str, float]:
    first, last = steps[0].before, steps[-1].after
    mitral, aortic, distal = (
        fsum((step.after.time - step.before.time) * flow(step) for step in steps)
        for flow in (
            lambda step: step.ventricular_fluxes[ROOT][0],
            lambda step: step.ventricular_fluxes[ROOT][1],
            lambda step: step.boundary_fluxes[ARTERY].outlet.area,
        )
    )
    artery_change = model.solver.vessels[ARTERY].operator.grid.cell_width * fsum(
        new.area - old.area
        for old, new in zip(first.states[ARTERY], last.states[ARTERY], strict=True)
    )
    chamber_change = last.ventricular_states[ROOT].volume - first.ventricular_states[ROOT].volume
    return {
        'arterial_residual_m3': fsum((artery_change, -aortic, distal)),
        'ventricular_residual_m3': fsum((chamber_change, -mitral, aortic)),
    }


def measure_beat(
    model: Benchmark,
    initial: NetworkSnapshot,
    protocol: Protocol,
) -> Beat:
    """Measure one cycle, using the accepted inlet flow and its conjugate pressure."""
    period = model.period
    intervals = protocol.sample_intervals
    phase_grid = [period * i / intervals for i in range(intervals + 1)]
    third_order = model.solver.accuracy_order != 1
    steps: list[NetworkStep] = []
    trajectory = list(
        model.solve(
            initial,
            period,
            time_stops=phase_grid[1:-1] if third_order else (),
            on_step=steps.append if third_order else None,
        )
    )
    times = [snapshot.time for snapshot in trajectory]
    chambers = [snapshot.ventricular_states[ROOT] for snapshot in trajectory]
    if third_order:
        inlet_key = (ARTERY, VesselEnd.INLET)
        final_faces = model.solver.instantaneous_boundary_states(trajectory[-1])
        roots = [
            *(step.boundary_states[inlet_key].state for step in steps),
            final_faces[inlet_key].state,
        ]
        aortic_flow = [root.flow for root in roots]
        step_chambers = chambers
    else:
        # The extra step supplies the boundary flux at the final phase-grid point.
        final = trajectory[-1]
        snapshots = model.solver.solve(
            final.states,
            start_time=period,
            end_time=2 * period,
            initial_capacitor_pressures=final.capacitor_pressures,
            initial_ventricular_states=final.ventricular_states,
        )
        next(snapshots)
        after_cycle = next(snapshots)
        step_chambers = [*chambers[1:], after_cycle.ventricular_states[ROOT]]
        aortic_flow = [state.aortic.flow for state in step_chambers]
        roots = [
            prescribed_inlet_state(model.wall, snapshot.states[ARTERY][0], flow=flow)
            for snapshot, flow in zip(trajectory, aortic_flow, strict=True)
        ]
    raw = {
        'lv_volume_m3': [state.volume for state in chambers],
        'lv_pressure_pa': [
            model.inlet.ventricle.pressure(t, s.volume)
            for t, s in zip(times, chambers, strict=True)
        ],
        'aortic_flow_m3_per_s': aortic_flow,
        'mitral_flow_m3_per_s': [state.mitral.flow for state in step_chambers],
        'aortic_pressure_pa': [model.wall.pressure(root.area) for root in roots],
        'aortic_velocity_m_per_s': [root.velocity for root in roots],
        'aortic_wave_speed_m_per_s': [model.wall.wave_speed(root.area) for root in roots],
        'capacitor_pressure_pa': [snapshot.capacitor_pressures[OUTLET] for snapshot in trajectory],
        'aortic_opening': [state.aortic.opening for state in chambers],
        'mitral_opening': [state.mitral.opening for state in chambers],
    }
    traces = {
        'time_s': phase_grid,
        **{
            name: [_interpolate(times, values, t) for t in phase_grid]
            for name, values in raw.items()
        },
    }
    pressure, flow = traces['aortic_pressure_pa'], traces['aortic_flow_m3_per_s']
    impedance = _impedance(pressure, flow)
    traces['forward_pressure_pa'] = [
        (p + impedance * q) / 2 for p, q in zip(pressure, flow, strict=True)
    ]
    speed = traces['aortic_wave_speed_m_per_s']
    velocity = traces['aortic_velocity_m_per_s']
    step = period / intervals
    intensity = []
    for i in range(intervals):
        rho_c = model.wall.density * (speed[i] + speed[i + 1]) / 2
        dp, du = pressure[i + 1] - pressure[i], velocity[i + 1] - velocity[i]
        intensity.append(((dp + rho_c * du) / (2 * step)) ** 2 / rho_c)
    traces['forward_intensity_w_per_m2_per_s2'] = [intensity[-1], *intensity]

    ejection = _crossings(times, aortic_flow, protocol.ejection_threshold_ml_per_s * ML)
    onset, end = ejection[0], ejection[-1]
    ejection_indices = [i for i, t in enumerate(phase_grid) if onset <= t <= end]
    forward_index = max(ejection_indices, key=traces['forward_pressure_pa'].__getitem__)
    peak_flow = max(range(len(times)), key=aortic_flow.__getitem__)
    peak_lv = max(range(len(times)), key=raw['lv_pressure_pa'].__getitem__)
    timesteps = [t1 - t0 for t0, t1 in pairwise(times)]
    volume = raw['lv_volume_m3']
    end_diastole = volume.index(max(volume))
    integrated_flows = (
        [step.ventricular_fluxes[ROOT][1] for step in steps] if third_order else aortic_flow[:-1]
    )
    net_aortic_volume = fsum(q * dt for q, dt in zip(integrated_flows, timesteps, strict=True))
    capacitor = raw['capacitor_pressure_pa']
    events = {
        name: _crossings(times, raw[name], 0.5) for name in ('aortic_opening', 'mitral_opening')
    }
    events['ejection'] = [onset, end]
    return Beat(
        traces,
        {
            'end_diastolic_volume_ml': max(volume) / ML,
            'end_systolic_volume_ml': min(volume) / ML,
            'end_diastolic_pressure_mmhg': raw['lv_pressure_pa'][end_diastole] / MMHG,
            'stroke_volume_ml': (max(volume) - min(volume)) / ML,
            'net_aortic_volume_ml': net_aortic_volume / ML,
            'ejection_duration_ms': (end - onset) * 1000,
            'peak_lv_pressure_mmhg': raw['lv_pressure_pa'][peak_lv] / MMHG,
            'peak_lv_pressure_after_ejection_ms': (times[peak_lv] - onset) * 1000,
            'peak_aortic_flow_ml_per_s': aortic_flow[peak_flow] / ML,
            'peak_aortic_flow_after_ejection_ms': (times[peak_flow] - onset) * 1000,
            'peak_forward_pressure_after_ejection_ms': (phase_grid[forward_index] - onset) * 1000,
            'separation_impedance_mmhg_s_per_ml': impedance * ML / MMHG,
        },
        events,
        {
            'lv_volume_ml': (chambers[-1].volume - chambers[0].volume) / ML,
            'capacitor_pressure_pa': capacitor[-1] - capacitor[0],
            'aortic_opening': chambers[-1].aortic.opening - chambers[0].aortic.opening,
            'mitral_opening': chambers[-1].mitral.opening - chambers[0].mitral.opening,
            'aortic_valve_flow_ml_per_s': (chambers[-1].aortic.flow - chambers[0].aortic.flow) / ML,
            'mitral_valve_flow_ml_per_s': (chambers[-1].mitral.flow - chambers[0].mitral.flow) / ML,
        },
        max(timesteps),
        _beat_balance(model, steps) if third_order else None,
    )


def refinement_errors(beat: Beat, reference: Beat) -> dict[str, float]:
    """Compare a phase-aligned PV loop, aortic flow and beat scalars."""
    columns = {
        'lv_volume_m3': ('lv_volume_rms_ml', ML),
        'lv_pressure_pa': ('lv_pressure_rms_mmhg', MMHG),
        'aortic_flow_m3_per_s': ('aortic_flow_rms_ml_per_s', ML),
    }
    errors = {}
    for column, (key, unit) in columns.items():
        pairs = zip(beat.traces[column], reference.traces[column], strict=True)
        errors[key] = sqrt(mean(((a - b) / unit) ** 2 for a, b in pairs))
    for key in ('stroke_volume_ml', 'net_aortic_volume_ml', 'ejection_duration_ms'):
        errors[key] = abs(beat.metrics[key] - reference.metrics[key])
    return errors


def generate(accuracy_order: Literal[1, 3], wall_gamma: float | None = None) -> dict:
    """Settle and refine both cardiac cases."""
    settings = read_inputs()
    protocol = settings.protocol
    cases = {}
    for name in settings.cases:
        runs = []
        durations = []
        cfl_values = protocol.cfl
        checkpoint = make_benchmark(
            settings,
            name,
            cfl_values[0],
            accuracy_order=accuracy_order,
            wall_gamma=wall_gamma,
        ).initial_state
        cold_start = encode_state(checkpoint)
        for i, cfl in enumerate(cfl_values):
            started = perf_counter()
            model = make_benchmark(
                settings, name, cfl, accuracy_order=accuracy_order, wall_gamma=wall_gamma
            )
            beats = protocol.initial_beats if i == 0 else protocol.refinement_beats
            checkpoint = deque(model.solve(checkpoint, model.period * beats), maxlen=1)[0]
            beat = measure_beat(model, checkpoint, protocol)
            runs.append(beat)
            elapsed = perf_counter() - started
            durations.append(elapsed)
            stdout.write(f'{name}, CFL {cfl}, {elapsed:.2f} s: {beat.metrics}\n')
            stdout.flush()
        refinements = []
        for cfl, run, elapsed in zip(cfl_values, runs, durations, strict=True):
            summary: dict[str, object] = {
                'cfl': cfl,
                'maximum_timestep_s': run.maximum_timestep_s,
                'metrics': run.metrics,
                'periodic_residuals': run.periodic_residuals,
                'errors_against_finest': refinement_errors(run, beat),
            }
            if run.conservation is not None:
                summary['conservation'] = run.conservation
                summary['wall_time_s'] = elapsed
            refinements.append(summary)
        cases[name] = {
            'cold_start': cold_start,
            'restart': encode_state(checkpoint),
            'events_s': beat.events_s,
            'traces_si': beat.traces,
            'refinements': refinements,
        }
    return {'schema_version': 1, 'cases': cases}


def main() -> None:
    """Settle and refine both cases, then save the cross-language baseline."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--accuracy-order', type=int, choices=(1, 3), default=3)
    parser.add_argument('--wall-gamma', type=float)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    output = args.output
    if output is None:
        output = (
            ASSETS / 'cardiac-benchmark-traces.json'
            if args.accuracy_order == 1 and args.wall_gamma is None
            else ASSETS.parent / 'build' / 'cardiac-benchmark-results.json'
        )
    data = generate(args.accuracy_order, args.wall_gamma)
    cases = data['cases']
    # Put waveform columns on single lines so that metadata and state arrays remain easy to read.
    document = json.dumps(data, indent=2, allow_nan=False)
    for case in cases.values():
        for column in case['traces_si'].values():
            expanded = json.dumps(column, indent=2).replace('\n', '\n        ')
            document = document.replace(expanded, json.dumps(column))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(document + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()

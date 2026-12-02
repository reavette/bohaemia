import json
from dataclasses import dataclass, replace
from itertools import pairwise
from math import floor, fsum, pi, sin
from pathlib import Path
from sys import stdout
from typing import NamedTuple

import pytest

from bohaemia import (
    BoundaryFluxes,
    CharacteristicPair,
    ElasticCharacteristics,
    ElasticFiniteVolume,
    ElasticVesselSolver,
    ExponentialWaveSpeedWallLaw,
    TerminalImpedance,
    UniformGrid,
    VesselEnd,
    VesselSnapshot,
    VesselState,
)

REFERENCE_FILE = Path(__file__).resolve().parents[1] / 'assets/pulse-reference.json'
REFERENCE = json.loads(REFERENCE_FILE.read_text(encoding='utf-8'))
TUBE = REFERENCE['tube']
EXPERIMENT = REFERENCE['experiment']
VERIFICATION = REFERENCE['verification']
EXPECTED = VERIFICATION['analytical']
TRANSIT_TIME = TUBE['length'] / TUBE['waveSpeed']
PULSE_DURATION = EXPERIMENT['pulseDuration'] * TRANSIT_TIME


class Peak(NamedTuple):
    """Signed peak pressure in Pa and its time in seconds."""

    time: float
    pressure: float


@dataclass(frozen=True)
class PulseResult:
    """Pulse diagnostics for one grid, CFL number and load."""

    probe_incident: Peak
    probe_reflected: Peak
    outlet_incident: Peak
    maximum_step: float
    volume_error: float


def _peak(samples: list[Peak], transit: float) -> Peak:
    centre = transit + PULSE_DURATION / 2
    half_width = VERIFICATION['peakSearchHalfWidthInPulseDurations'] * PULSE_DURATION
    return max(
        (sample for sample in samples if abs(sample.time - centre) <= half_width),
        key=lambda sample: abs(sample.pressure),
    )


def _solve_pulse(cells: int, cfl: float, load_ratio: float) -> PulseResult:
    wall = ExponentialWaveSpeedWallLaw(
        reference_area=pi * TUBE['radius'] ** 2,
        reference_pressure=TUBE['referencePressure'],
        reference_wave_speed=TUBE['waveSpeed'],
        density=TUBE['density'],
        alpha=TUBE['alpha'],
    )
    grid = UniformGrid(TUBE['length'], cells)
    operator = ElasticFiniteVolume(grid, wall)
    solver = ElasticVesselSolver(operator, cfl=cfl)
    characteristics = ElasticCharacteristics(wall)
    matched = TerminalImpedance.matched(wall)
    outlet = replace(matched, impedance=load_ratio * matched.impedance)
    initial = (VesselState(wall.reference_area, 0),) * cells

    probe_index = EXPERIMENT['probe'] * grid.length / grid.cell_width - 0.5
    left_index = floor(probe_index)
    weight = probe_index - left_index
    probe_incident: list[Peak] = []
    probe_reflected: list[Peak] = []
    boundary_samples: list[tuple[Peak, BoundaryFluxes]] = []
    volume_samples: list[tuple[float, float]] = []

    def split(area: float, flow: float) -> tuple[float, float]:
        pressure = wall.pressure(area) - wall.reference_pressure
        scaled_flow = matched.impedance * flow
        return (pressure + scaled_flow) / 2, (pressure - scaled_flow) / 2

    def boundaries(snapshot: VesselSnapshot) -> BoundaryFluxes:
        phase = snapshot.time / PULSE_DURATION
        incoming = 0.0
        if 0 < phase < 1:
            incident_pressure = TUBE['peakPressure'] * sin(pi * phase) ** 2
            incident_area = wall.area(wall.reference_pressure + incident_pressure)
            incoming = 2 * wall.characteristic_integral(incident_area)
        outgoing = characteristics.interior_invariant(snapshot.states[0], end=VesselEnd.INLET)
        inlet_state = characteristics.state_from_invariants(CharacteristicPair(incoming, outgoing))
        outlet_state = outlet.state(wall, snapshot.states[-1])
        forward, _ = split(outlet_state.area, outlet_state.flow)
        fluxes = BoundaryFluxes(
            operator.physical_flux(inlet_state), operator.physical_flux(outlet_state)
        )
        boundary_samples.append((Peak(snapshot.time, forward), fluxes))
        return fluxes

    end_time = EXPERIMENT['endTime'] * TRANSIT_TIME
    for snapshot in solver.solve(initial, end_time=end_time, boundary_fluxes=boundaries):
        volume = grid.cell_width * fsum(state.area for state in snapshot.states)
        volume_samples.append((snapshot.time, volume))

        left, right = snapshot.states[left_index : left_index + 2]
        area = left.area + weight * (right.area - left.area)
        flow = left.flow + weight * (right.flow - left.flow)
        forward, backward = split(area, flow)
        probe_incident.append(Peak(snapshot.time, forward))
        probe_reflected.append(Peak(snapshot.time, backward))

    initial_volume = grid.length * wall.reference_area
    integrated_inflow = max_step = 0.0
    max_volume_error = abs(volume_samples[0][1] - initial_volume)
    for ((start, _), (end, volume)), (outlet_peak, fluxes) in zip(
        pairwise(volume_samples),
        boundary_samples,
        strict=True,
    ):
        assert outlet_peak.time == start
        step = end - start
        max_step = max(max_step, step)
        integrated_inflow += step * (fluxes.inlet.area - fluxes.outlet.area)
        max_volume_error = max(max_volume_error, abs(volume - initial_volume - integrated_inflow))

    return PulseResult(
        _peak(probe_incident, EXPECTED['probeTransitSeconds']),
        _peak(probe_reflected, EXPECTED['probeReturnSeconds']),
        _peak([sample for sample, _ in boundary_samples], EXPECTED['outletTransitSeconds']),
        max_step,
        max_volume_error,
    )


def test_documented_elastic_pulse() -> None:
    assert TUBE['gamma'] == 0
    assert EXPECTED['outletTransitSeconds'] == pytest.approx(TRANSIT_TIME)
    assert EXPECTED['probeTransitSeconds'] == pytest.approx(EXPERIMENT['probe'] * TRANSIT_TIME)
    assert EXPECTED['probeReturnSeconds'] == pytest.approx((2 - EXPERIMENT['probe']) * TRANSIT_TIME)
    refinement = VERIFICATION['refinement']
    tolerances = VERIFICATION['tolerances']
    finest = max(refinement['spatialCellCounts'])
    spatial_cfl = refinement['spatialCfl']
    ratio = refinement['impedanceRatio']
    settings = dict.fromkeys(
        [
            *((cells, spatial_cfl, ratio) for cells in refinement['spatialCellCounts']),
            *(
                (refinement['temporalCellCount'], cfl, ratio)
                for cfl in refinement['temporalCflNumbers']
            ),
            *((finest, spatial_cfl, load['impedanceRatio']) for load in EXPECTED['loads']),
        ]
    )

    results = {setting: _solve_pulse(*setting) for setting in settings}
    stdout.write(
        'cells  CFL    Z/Zc  max dt (ms)  probe t+ (ms)  probe p+ (Pa)'
        '  outlet t+ (ms)  outlet p+ (Pa)  probe t- (ms)  probe p- (Pa)  max volume error (m³)\n'
    )
    for (cells, cfl, load), result in results.items():
        stdout.write(
            f'{cells:5d}  {cfl:5.3f}  {load:4.1f}  {1e3 * result.maximum_step:11.4f}'
            f'  {1e3 * result.probe_incident.time:13.3f}  {result.probe_incident.pressure:13.2f}'
            f'  {1e3 * result.outlet_incident.time:14.3f}  {result.outlet_incident.pressure:14.2f}'
            f'  {1e3 * result.probe_reflected.time:13.3f}  {result.probe_reflected.pressure:13.2f}'
            f'  {result.volume_error:20.3e}\n'
        )
        assert result.volume_error <= tolerances['volumeBalanceCubicMetres']

    spatial_results = (
        results[cells, spatial_cfl, ratio] for cells in refinement['spatialCellCounts']
    )
    for coarse, fine in pairwise(spatial_results):
        assert coarse.probe_incident.pressure < fine.probe_incident.pressure
        assert abs(coarse.probe_reflected.pressure) < abs(fine.probe_reflected.pressure)

    temporal_steps = (
        results[refinement['temporalCellCount'], cfl, ratio].maximum_step
        for cfl in refinement['temporalCflNumbers']
    )
    assert all(coarse > fine for coarse, fine in pairwise(temporal_steps))

    for load in EXPECTED['loads']:
        result = results[finest, spatial_cfl, load['impedanceRatio']]
        half_pulse = PULSE_DURATION / 2
        assert result.probe_incident.time - half_pulse == pytest.approx(
            EXPECTED['probeTransitSeconds'],
            abs=tolerances['peakTimeSeconds'],
        )
        assert result.outlet_incident.time - half_pulse == pytest.approx(
            EXPECTED['outletTransitSeconds'],
            abs=tolerances['peakTimeSeconds'],
        )
        assert result.probe_incident.pressure == pytest.approx(
            TUBE['peakPressure'],
            abs=tolerances['incidentProbePeakPa'],
        )
        expected_reflection = load['reflectedPeakPa']
        load_ratio = load['impedanceRatio']
        assert expected_reflection == pytest.approx(
            TUBE['peakPressure'] * (load_ratio - 1) / (load_ratio + 1),
        )
        if expected_reflection:
            assert result.probe_reflected.time - half_pulse == pytest.approx(
                EXPECTED['probeReturnSeconds'],
                abs=tolerances['peakTimeSeconds'],
            )
            reflection_tolerance = tolerances['reflectedProbePeakPa']
        else:
            reflection_tolerance = tolerances['matchedReflectionPa']
        assert result.probe_reflected.pressure == pytest.approx(
            expected_reflection,
            abs=reflection_tolerance,
        )

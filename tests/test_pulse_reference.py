from dataclasses import dataclass, replace
from itertools import pairwise
from math import floor, fsum, pi, sin
from sys import stdout
from typing import NamedTuple

import pytest

from bohaemia.boundary_conditions import TerminalImpedance
from bohaemia.discretisation import (
    BoundaryFluxes,
    ElasticFiniteVolume,
    ElasticVesselSolver,
    UniformGrid,
    VesselSnapshot,
)
from bohaemia.vessel import (
    CharacteristicPair,
    ElasticCharacteristics,
    ExponentialWaveSpeedWallLaw,
    VesselEnd,
    VesselState,
)
from tools._pulse_inputs import read_pulse_reference

REFERENCE = read_pulse_reference()
TUBE = REFERENCE.tube
EXPERIMENT = REFERENCE.experiment
VERIFICATION = REFERENCE.verification
EXPECTED = VERIFICATION.analytical
REFINEMENT = VERIFICATION.refinement
TRANSIT_TIME = TUBE.length / TUBE.wave_speed
PULSE_DURATION = EXPERIMENT.pulse_duration * TRANSIT_TIME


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
    half_width = VERIFICATION.peak_search_half_width_in_pulse_durations * PULSE_DURATION
    return max(
        (sample for sample in samples if abs(sample.time - centre) <= half_width),
        key=lambda sample: abs(sample.pressure),
    )


def _solve_pulse(cells: int, cfl: float, load_ratio: float) -> PulseResult:
    wall = ExponentialWaveSpeedWallLaw(
        reference_area=pi * TUBE.radius**2,
        reference_pressure=TUBE.reference_pressure,
        reference_wave_speed=TUBE.wave_speed,
        density=TUBE.density,
        alpha=TUBE.alpha,
    )
    grid = UniformGrid(TUBE.length, cells)
    operator = ElasticFiniteVolume(grid, wall)
    solver = ElasticVesselSolver(operator, cfl=cfl, accuracy_order=1)
    characteristics = ElasticCharacteristics(wall)
    matched = TerminalImpedance.matched(wall)
    outlet = replace(matched, impedance=load_ratio * matched.impedance)
    initial = (VesselState(wall.reference_area, 0),) * cells

    probe_index = EXPERIMENT.probe * grid.length / grid.cell_width - 0.5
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
            incident_pressure = TUBE.peak_pressure * sin(pi * phase) ** 2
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

    end_time = EXPERIMENT.end_time * TRANSIT_TIME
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
        _peak(probe_incident, EXPECTED.probe_transit_seconds),
        _peak(probe_reflected, EXPECTED.probe_return_seconds),
        _peak([sample for sample, _ in boundary_samples], EXPECTED.outlet_transit_seconds),
        max_step,
        max_volume_error,
    )


def _report_results(results: dict[tuple[int, float, float], PulseResult]) -> None:
    tolerances = VERIFICATION.tolerances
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
        assert result.volume_error <= tolerances.volume_balance_cubic_metres


def _verify_terminal_load(
    result: PulseResult, *, load_ratio: float, expected_reflection: float
) -> None:
    tolerances = VERIFICATION.tolerances
    half_pulse = PULSE_DURATION / 2
    assert result.probe_incident.time - half_pulse == pytest.approx(
        EXPECTED.probe_transit_seconds,
        abs=tolerances.peak_time_seconds,
    )
    assert result.outlet_incident.time - half_pulse == pytest.approx(
        EXPECTED.outlet_transit_seconds,
        abs=tolerances.peak_time_seconds,
    )
    assert result.probe_incident.pressure == pytest.approx(
        TUBE.peak_pressure,
        abs=tolerances.incident_probe_peak_pa,
    )
    assert expected_reflection == pytest.approx(
        TUBE.peak_pressure * (load_ratio - 1) / (load_ratio + 1),
    )
    if expected_reflection:
        assert result.probe_reflected.time - half_pulse == pytest.approx(
            EXPECTED.probe_return_seconds,
            abs=tolerances.peak_time_seconds,
        )
        reflection_tolerance = tolerances.reflected_probe_peak_pa
    else:
        reflection_tolerance = tolerances.matched_reflection_pa
    assert result.probe_reflected.pressure == pytest.approx(
        expected_reflection,
        abs=reflection_tolerance,
    )


def test_documented_elastic_pulse() -> None:
    assert TUBE.gamma == 0
    assert EXPECTED.outlet_transit_seconds == pytest.approx(TRANSIT_TIME)
    assert EXPECTED.probe_transit_seconds == pytest.approx(EXPERIMENT.probe * TRANSIT_TIME)
    assert EXPECTED.probe_return_seconds == pytest.approx((2 - EXPERIMENT.probe) * TRANSIT_TIME)
    refinement = REFINEMENT
    finest = max(refinement.spatial_cell_counts)
    spatial_cfl = refinement.spatial_cfl
    ratio = refinement.impedance_ratio
    settings = dict.fromkeys(
        [
            *((cells, spatial_cfl, ratio) for cells in refinement.spatial_cell_counts),
            *(
                (refinement.temporal_cell_count, cfl, ratio)
                for cfl in refinement.temporal_cfl_numbers
            ),
        ]
    )

    results = {setting: _solve_pulse(*setting) for setting in settings}
    _report_results(results)

    spatial_results = (
        results[cells, spatial_cfl, ratio] for cells in refinement.spatial_cell_counts
    )
    for coarse, fine in pairwise(spatial_results):
        assert coarse.probe_incident.pressure < fine.probe_incident.pressure
        assert abs(coarse.probe_reflected.pressure) < abs(fine.probe_reflected.pressure)

    temporal_steps = (
        results[refinement.temporal_cell_count, cfl, ratio].maximum_step
        for cfl in refinement.temporal_cfl_numbers
    )
    assert all(coarse > fine for coarse, fine in pairwise(temporal_steps))

    for load in EXPECTED.loads:
        if load.impedance_ratio == ratio:
            _verify_terminal_load(
                results[finest, spatial_cfl, ratio],
                load_ratio=ratio,
                expected_reflection=load.reflected_peak_pa,
            )


@pytest.mark.parametrize(
    ('load_ratio', 'expected_reflection'),
    [
        pytest.param(load.impedance_ratio, load.reflected_peak_pa, id=f'Z={load.impedance_ratio:g}')
        for load in EXPECTED.loads
        if load.impedance_ratio != REFINEMENT.impedance_ratio
    ],
)
def test_documented_elastic_pulse_terminal_load(
    load_ratio: float, expected_reflection: float
) -> None:
    cells = max(REFINEMENT.spatial_cell_counts)
    cfl = REFINEMENT.spatial_cfl
    result = _solve_pulse(cells, cfl, load_ratio)
    _report_results({(cells, cfl, load_ratio): result})
    _verify_terminal_load(result, load_ratio=load_ratio, expected_reflection=expected_reflection)

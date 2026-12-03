from itertools import pairwise
from math import exp, expm1, fsum, inf, pi, sin

import pytest

from bohaemia.boundary_conditions import (
    NetworkInlet,
    WindkesselOutlet,
)
from bohaemia.discretisation import (
    ElasticFiniteVolume,
    UniformGrid,
)
from bohaemia.network import (
    ElasticNetworkSolver,
    NetworkVessel,
)
from bohaemia.vessel import (
    ElasticCharacteristics,
    ExponentialWaveSpeedWallLaw,
    VesselEnd,
    VesselState,
)


def test_zero_inflow_pressure_decay() -> None:
    outlet = WindkesselOutlet(1e7, 5e7, 2e-9, 8000)
    initial = 8700
    pressure = initial
    elapsed = 0.0
    for step in (0.0001, 0.003, 0.007, 0.09, 0.3, 4.0):
        pressure = outlet.advance_pressure(capacitor_pressure=pressure, flow=0, timestep=step)
        elapsed += step
        expected = 8000 + (initial - 8000) * exp(-elapsed / 0.1)
        assert pressure == pytest.approx(expected, rel=0, abs=4e-12)


@pytest.mark.parametrize('flow', [2e-5, -2e-5])
def test_steady_pressure_drop(wall: ExponentialWaveSpeedWallLaw, flow: float) -> None:
    outlet = WindkesselOutlet(2e7, 6e7, 2e-9, wall.reference_pressure)
    capacitor_pressure = outlet.distal_pressure + outlet.distal_resistance * flow
    expected_drop = (outlet.proximal_resistance + outlet.distal_resistance) * flow
    area = wall.area(outlet.distal_pressure + expected_drop)
    steady = VesselState(area, flow)

    for timestep in (1e-6, 0.01, 1.0):
        state, new_pressure = outlet.step(
            wall, steady, capacitor_pressure=capacitor_pressure, timestep=timestep
        )
        assert state.area == pytest.approx(area, rel=0, abs=1e-18)
        assert state.flow == pytest.approx(flow, rel=0, abs=1e-17)
        assert new_pressure == pytest.approx(capacitor_pressure, rel=0, abs=5e-12)
        assert wall.pressure(state.area) - outlet.distal_pressure == pytest.approx(expected_drop)


def test_coupled_outlet_conserves_vessel_and_compliance_volume(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    outlet = WindkesselOutlet(2e7, 7e7, 2e-9, wall.reference_pressure)
    operator = ElasticFiniteVolume(UniformGrid(0.18, 6), wall)
    characteristics = ElasticCharacteristics(wall)
    pulse_duration = 0.055
    end_time = 0.19

    def inlet(time: float) -> float:
        return 2e-5 * sin(pi * time / pulse_duration) ** 2 if time < pulse_duration else 0.0

    solver = ElasticNetworkSolver(
        {'tube': NetworkVessel(operator, 'inlet', 'terminal')},
        {'inlet': NetworkInlet(inlet), 'terminal': outlet},
        accuracy_order=1,
    )
    initial = {'tube': (VesselState(wall.reference_area, 0),) * operator.grid.cell_count}
    resting = list(solver.solve(initial, start_time=0.1, end_time=0.117))
    assert all(step.states == initial for step in resting)
    assert all(step.capacitor_pressures == {'terminal': outlet.distal_pressure} for step in resting)

    trajectory = list(solver.solve(initial, end_time=end_time))
    assert trajectory[0].capacitor_pressures == {'terminal': outlet.distal_pressure}
    assert trajectory[-1].time == end_time
    peak_pressure = max(step.capacitor_pressures['terminal'] for step in trajectory)
    assert peak_pressure > trajectory[-1].capacitor_pressures['terminal'] > outlet.distal_pressure

    for before, after in pairwise(trajectory):
        dt = after.time - before.time
        pressure_before = before.capacitor_pressures['terminal']
        pressure_after = after.capacitor_pressures['terminal']
        interior = before.states['tube'][-1]
        state, solved_pressure = outlet.step(
            wall, interior, capacitor_pressure=pressure_before, timestep=dt
        )
        assert solved_pressure == pressure_after
        assert wall.pressure(state.area) - pressure_after == pytest.approx(
            outlet.proximal_resistance * state.flow, rel=0, abs=1e-9
        )
        assert characteristics.interior_invariant(state, end=VesselEnd.OUTLET) == pytest.approx(
            characteristics.interior_invariant(interior, end=VesselEnd.OUTLET)
        )

        scaled_dt = dt / outlet.time_constant
        initial_distal_flow = (pressure_before - outlet.distal_pressure) / outlet.distal_resistance
        mean_distal_flow = state.flow + (initial_distal_flow - state.flow) * (
            -expm1(-scaled_dt) / scaled_dt
        )
        vessel_volume_change = operator.grid.cell_width * fsum(
            new.area - old.area
            for old, new in zip(before.states['tube'], after.states['tube'], strict=True)
        )
        compliance_volume_change = outlet.compliance * (pressure_after - pressure_before)
        assert vessel_volume_change == pytest.approx(
            dt * (inlet(before.time) - state.flow), rel=0, abs=1e-19
        )
        assert vessel_volume_change + compliance_volume_change == pytest.approx(
            dt * (inlet(before.time) - mean_distal_flow), rel=0, abs=1e-19
        )

    checkpoint = trajectory[len(trajectory) // 2]
    resumed = list(
        solver.solve(
            checkpoint.states,
            start_time=checkpoint.time,
            end_time=trajectory[-1].time,
            initial_capacitor_pressures=checkpoint.capacitor_pressures,
        )
    )
    assert resumed == trajectory[len(trajectory) // 2 :]


@pytest.mark.parametrize(
    ('pressures', 'diagnostic'),
    [({}, 'expected initial capacitor pressures'), ({'terminal': inf}, r"node 'terminal'.*finite")],
)
def test_rejects_invalid_initial_capacitor_pressures(
    wall: ExponentialWaveSpeedWallLaw, pressures: dict[str, float], diagnostic: str
) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.18, 1), wall)
    solver = ElasticNetworkSolver(
        {'tube': NetworkVessel(operator, 'inlet', 'terminal')},
        {'inlet': NetworkInlet(lambda _: 0), 'terminal': WindkesselOutlet(1e7, 5e7, 2e-9, 10_000)},
        accuracy_order=1,
    )
    initial = {'tube': (VesselState(wall.reference_area, 0),)}
    trajectory = solver.solve(initial, end_time=0, initial_capacitor_pressures=pressures)
    with pytest.raises(ValueError, match=diagnostic):
        next(trajectory)

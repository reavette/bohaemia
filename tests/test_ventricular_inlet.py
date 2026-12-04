from bisect import bisect_right
from dataclasses import replace
from itertools import pairwise
from math import fsum
from sys import stdout
from typing import TYPE_CHECKING

import pytest

from bohaemia.boundary_conditions import (
    JunctionEndpoint,
    NetworkInlet,
    TerminalImpedance,
    VentricularInlet,
    VentricularInletState,
    WindkesselOutlet,
)
from bohaemia.discretisation import ElasticFiniteVolume, UniformGrid
from bohaemia.heart import IdealValve, MynardValve
from bohaemia.network import ElasticNetworkSolver, NetworkVessel
from bohaemia.vessel import ElasticCharacteristics, VesselEnd, VesselState

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from bohaemia.heart import LeftVentricle
    from bohaemia.network import NetworkSnapshot
    from bohaemia.vessel import ExponentialWaveSpeedWallLaw


INITIAL = VentricularInletState(volume=97e-6)


def _inlet(chamber: LeftVentricle, aortic: IdealValve | MynardValve) -> VentricularInlet:
    return VentricularInlet(chamber, IdealValve(3e6), aortic, atrial_pressure=lambda _: 1600)


def _network(
    operator: ElasticFiniteVolume,
    inlet: VentricularInlet | NetworkInlet,
    outlet: TerminalImpedance | WindkesselOutlet,
) -> ElasticNetworkSolver:
    return ElasticNetworkSolver(
        {'tube': NetworkVessel(operator, 'root', 'outlet')},
        {'root': inlet, 'outlet': outlet},
        accuracy_order=1,
    )


def _rest(operator: ElasticFiniteVolume) -> dict[str, tuple[VesselState, ...]]:
    return {'tube': (VesselState(operator.wall.reference_area, 0),) * operator.grid.cell_count}


def test_dynamic_root_volume_balance_and_valve_residual(
    chamber: LeftVentricle, wall: ExponentialWaveSpeedWallLaw
) -> None:
    grid = UniformGrid(0.3, 12)
    operator = ElasticFiniteVolume(grid, wall)
    valve = MynardValve(0, 3.5e-4, 0.01, wall.density, 0.12, 0.12)
    inlet = _inlet(chamber, valve)
    outlet = TerminalImpedance.matched(wall)
    solver = _network(operator, inlet, outlet)
    trajectory = solver.solve(
        _rest(operator), initial_ventricular_states={'root': INITIAL}, end_time=0.58
    )
    characteristics = ElasticCharacteristics(wall)
    minimum_resolved_area = 1e-5
    openings = []
    for before, after in pairwise(trajectory):
        dt = after.time - before.time
        old, new = before.ventricular_states['root'], after.ventricular_states['root']
        states = before.states['tube']
        endpoint = JunctionEndpoint(VesselEnd.INLET, operator, states[0])
        boundary, resolved = inlet.step(endpoint, old, time=before.time, timestep=dt)
        assert new == resolved
        assert new.aortic.flow == boundary.flow
        assert characteristics.interior_invariant(boundary, end=VesselEnd.INLET) == pytest.approx(
            characteristics.interior_invariant(states[0], end=VesselEnd.INLET), rel=0, abs=1e-13
        )
        assert new.volume - old.volume == pytest.approx(
            dt * (new.mitral.flow - boundary.flow), abs=1e-18
        )
        volume_change = grid.cell_width * fsum(
            b.area - a.area for a, b in zip(states, after.states['tube'], strict=True)
        )
        assert volume_change == pytest.approx(
            dt * (boundary.flow - outlet.state(wall, states[-1]).flow), abs=1e-18
        )

        area = valve.maximum_area * new.aortic.opening
        openings.append(new.aortic.opening)
        drop = chamber.pressure(before.time, old.volume) - wall.pressure(boundary.area)
        updated_gate = replace(old.aortic, opening=new.aortic.opening)
        assert boundary.flow == pytest.approx(
            valve.flow_after_step(updated_gate, pressure_drop=drop, timestep=dt), abs=1e-16, rel=0
        )
        if area >= minimum_resolved_area:
            flow = boundary.flow
            bernoulli = wall.density * flow * abs(flow) / (2 * area**2)
            inertance = wall.density * valve.effective_length / area
            assert drop == pytest.approx(
                bernoulli + inertance * (flow - old.aortic.flow) / dt, abs=1e-7
            )
        elif not area:
            assert boundary.flow == 0
    threshold = 0.5
    assert openings[0] < threshold < max(openings)
    assert openings[-1] < threshold


def _sample_at(
    trajectory: Sequence[NetworkSnapshot], value: Callable[[NetworkSnapshot], float]
) -> Callable[[float], float]:
    times = tuple(state.time for state in trajectory)
    values = tuple(map(value, trajectory))

    def sample(time: float) -> float:
        index = bisect_right(times, time) - 1
        if index == len(times) - 1:
            return values[index]
        fraction = (time - times[index]) / (times[index + 1] - times[index])
        return values[index] + fraction * (values[index + 1] - values[index])

    return sample


def test_distal_reflection_changes_ongoing_ejection(
    chamber: LeftVentricle, wall: ExponentialWaveSpeedWallLaw
) -> None:
    grid = UniformGrid(0.3, 40)
    operator = ElasticFiniteVolume(grid, wall)
    inlet = _inlet(chamber, IdealValve(3e6))
    matched = TerminalImpedance.matched(wall)
    reflective = replace(matched, impedance=2 * matched.impedance)
    control, reflected = (
        list(
            _network(operator, inlet, outlet).solve(
                _rest(operator), initial_ventricular_states={'root': INITIAL}, end_time=0.32
            )
        )
        for outlet in (matched, reflective)
    )
    characteristics = ElasticCharacteristics(wall)

    def returning_invariant(snapshot: NetworkSnapshot) -> float:
        return characteristics.invariants(snapshot.states['tube'][0]).minus

    def flow(snapshot: NetworkSnapshot) -> float:
        return snapshot.ventricular_states['root'].aortic.flow

    control_wave = _sample_at(control, returning_invariant)
    control_flow = _sample_at(control, flow)
    ejection_threshold = 1e-5
    reflection_threshold = -0.01
    onset = next(snapshot.time for snapshot in control if flow(snapshot) > ejection_threshold)
    transit = 2 * grid.length / wall.reference_wave_speed
    returning = next(
        snapshot
        for snapshot in reflected
        if returning_invariant(snapshot) - control_wave(snapshot.time) < reflection_threshold
    )
    assert returning.time - onset == pytest.approx(transit, abs=0.025)
    assert 0 < flow(returning) < control_flow(returning.time)
    stdout.write(
        f'Returning wave detected {1e3 * (returning.time - onset):.2f} ms after ejection onset. '
        f'Ejection at arrival changed from {1e6 * control_flow(returning.time):.2f} '
        f'to {1e6 * flow(returning):.2f} mL/s.\n'
    )


def test_prescribed_flow_replay_reproduces_probes_and_load(
    chamber: LeftVentricle, wall: ExponentialWaveSpeedWallLaw
) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 20), wall)
    inlet = _inlet(chamber, IdealValve(3e6))
    outlet = WindkesselOutlet(2e7, 7e7, 6e-9, 0)
    pressures = {'outlet': wall.reference_pressure}
    end_time = 0.48
    solver = _network(operator, inlet, outlet)
    coupled = list(
        solver.solve(
            _rest(operator),
            initial_ventricular_states={'root': INITIAL},
            initial_capacitor_pressures=pressures,
            end_time=end_time,
        )
    )
    times = tuple(snapshot.time for snapshot in coupled[:-1])
    flows = tuple(snapshot.ventricular_states['root'].aortic.flow for snapshot in coupled[1:])
    assert min(flows) == 0 < max(flows)

    checkpoint_index = len(coupled) // 2
    checkpoint, following = coupled[checkpoint_index : checkpoint_index + 2]
    resumed = list(
        solver.solve(
            checkpoint.states,
            start_time=checkpoint.time,
            end_time=following.time,
            initial_capacitor_pressures=checkpoint.capacitor_pressures,
            initial_ventricular_states=checkpoint.ventricular_states,
        )
    )
    assert resumed == [checkpoint, following]

    def recorded_flow(time: float) -> float:
        return flows[bisect_right(times, time + 1e-12) - 1]

    replay = _network(operator, NetworkInlet(recorded_flow), outlet).solve(
        _rest(operator),
        initial_capacitor_pressures=pressures,
        end_time=end_time,
    )
    for original, recorded in zip(coupled, replay, strict=True):
        assert original.time == pytest.approx(recorded.time, abs=1e-12, rel=0)
        assert original.capacitor_pressures['outlet'] == pytest.approx(
            recorded.capacitor_pressures['outlet'], abs=1e-5, rel=0
        )
        for index in (2, 10, 17):
            expected = original.states['tube'][index]
            actual = recorded.states['tube'][index]
            assert wall.pressure(actual.area) == pytest.approx(
                wall.pressure(expected.area), abs=1e-5, rel=0
            )
            assert actual.velocity == pytest.approx(expected.velocity, abs=1e-9, rel=0)


def test_ventricular_inlet_requires_an_initial_state(
    chamber: LeftVentricle, wall: ExponentialWaveSpeedWallLaw
) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 2), wall)
    solver = _network(operator, _inlet(chamber, IdealValve(3e6)), TerminalImpedance.matched(wall))
    with pytest.raises(ValueError, match=r"expected initial ventricular states for \['root'\]"):
        next(solver.solve(_rest(operator), end_time=0))

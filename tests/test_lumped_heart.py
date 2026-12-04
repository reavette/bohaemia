from collections import deque
from dataclasses import replace
from itertools import pairwise
from math import exp, fsum
from sys import stdout
from typing import TYPE_CHECKING

import pytest

from bohaemia.boundary_conditions import WindkesselOutlet
from bohaemia.heart import (
    IdealValve,
    LeftVentricle,
    LumpedHeartState,
    LumpedLeftHeart,
    MynardValve,
    ValveState,
)

if TYPE_CHECKING:
    from collections.abc import Callable, Iterable

INITIAL = LumpedHeartState(time=0, volume=97e-6, capacitor_pressure=10_000)
LOAD = WindkesselOutlet(
    proximal_resistance=5.3e6, distal_resistance=1.57e8, compliance=6.6e-9, distal_pressure=0
)
ATRIAL_PRESSURE = 1600


def _dynamic_valve(maximum_area: float) -> MynardValve:
    return MynardValve(
        minimum_area=0,
        maximum_area=maximum_area,
        effective_length=0.01,
        density=1060,
        opening_rate=0.12,
        closing_rate=0.12,
    )


def _heart(chamber: LeftVentricle, *, dynamic: bool) -> LumpedLeftHeart:
    return LumpedLeftHeart(
        ventricle=chamber,
        mitral_valve=_dynamic_valve(5e-4) if dynamic else IdealValve(3e6),
        aortic_valve=_dynamic_valve(3.5e-4) if dynamic else IdealValve(3e6),
        load=LOAD,
        atrial_pressure=lambda _: ATRIAL_PRESSURE,
        accuracy_order=1,
    )


@pytest.mark.parametrize('dynamic', [False, True])
def test_third_order_lumped_load_converges(chamber: LeftVentricle, *, dynamic: bool) -> None:
    heart = replace(_heart(chamber, dynamic=dynamic), accuracy_order=3)
    start = LumpedHeartState(0.2, 95e-6, 10_000, ValveState(0.1, -1e-6), ValveState(0.9, 2e-4))

    def pressure(timestep: float) -> float:
        snapshots = heart.solve(start, end_time=0.2008, timestep=timestep)
        return deque(snapshots, maxlen=1)[0].capacitor_pressure

    reference = pressure(0.0000015625)
    coarse_error = abs(pressure(0.0001) - reference)
    fine_error = abs(pressure(0.00005) - reference)
    minimum_reduction = 6
    assert coarse_error > minimum_reduction * fine_error


def test_third_order_lumped_load_resolves_ideal_valve_opening(chamber: LeftVentricle) -> None:
    opening_time = 0.017
    initial = LumpedHeartState(0.0, INITIAL.volume, 30_000)
    heart = replace(
        _heart(chamber, dynamic=False),
        accuracy_order=3,
        atrial_pressure=lambda t: chamber.pressure(t, initial.volume) + 1_000 * (t - opening_time),
    )
    states = list(heart.solve(initial, end_time=0.03, timestep=0.01))
    crossing = min(states, key=lambda state: abs(state.time - opening_time))
    assert crossing.time == pytest.approx(opening_time, abs=1e-9, rel=0)
    assert states[-1].mitral.opening == 1


@pytest.mark.parametrize('drop', [-300, 0, 300])
def test_ideal_valve_follows_the_pressure_drop(drop: float) -> None:
    result = IdealValve(3e6).advance(
        ValveState(1, 2e-5), pressure_drop=drop, series_resistance=2e6, timestep=0.001
    )
    assert result == ValveState(float(drop > 0), max(0, drop) / 5e6)


@pytest.mark.parametrize('drop', [-300, 300])
def test_dynamic_valve_step_satisfies_opening_and_flow_equations(drop: float) -> None:
    valve = _dynamic_valve(3.5e-4)
    old = ValveState(opening=0.4, flow=2e-6)
    dt = 0.001
    resistance = 2e6
    updated = valve.advance(old, pressure_drop=drop, series_resistance=resistance, timestep=dt)
    initial_drop = drop - resistance * old.flow
    factor = exp(-0.12 * abs(initial_drop) * dt)
    expected_opening = (1 - (1 - old.opening) * factor) if drop > 0 else old.opening * factor
    assert updated.opening == pytest.approx(expected_opening)
    assert updated.flow * drop > 0

    area = valve.maximum_area * updated.opening
    bernoulli = valve.density / (2 * area**2)
    inertance = valve.density * valve.effective_length / area
    assert drop - resistance * updated.flow == pytest.approx(
        bernoulli * updated.flow * abs(updated.flow) + inertance * (updated.flow - old.flow) / dt
    )


def test_sealed_dynamic_valve_has_no_reverse_flow() -> None:
    sealed = ValveState()
    updated = _dynamic_valve(3.5e-4).advance(sealed, pressure_drop=-300, timestep=0.001)
    assert updated == sealed


def test_ideal_valves_preserve_volume_during_isovolumic_phases(chamber: LeftVentricle) -> None:
    heart = _heart(chamber, dynamic=False)
    states = list(heart.solve(INITIAL, end_time=chamber.activation.period, timestep=0.001))
    saw_closed_valves = False
    for before, after in pairwise(states):
        ventricular = chamber.pressure(before.time, before.volume)
        afterload = after.capacitor_pressure + LOAD.proximal_resistance * after.aortic.flow
        assert bool(after.mitral.opening) == (ventricular < ATRIAL_PRESSURE)
        # Both valve drops share the same pressure datum.
        assert bool(after.aortic.opening) == (ventricular > afterload)
        assert after.aortic.flow == pytest.approx(max(ventricular - afterload, 0) / 3e6)
        dt = after.time - before.time
        assert after.capacitor_pressure == pytest.approx(
            LOAD.advance_pressure(
                capacitor_pressure=before.capacitor_pressure, flow=after.aortic.flow, timestep=dt
            )
        )
        if after.mitral.opening == after.aortic.opening == 0:
            saw_closed_valves = True
            assert after.mitral.flow == after.aortic.flow == 0
            assert before.volume == after.volume
    assert saw_closed_valves


@pytest.mark.parametrize('dynamic', [False, True], ids=['ideal', 'mynard'])
def test_volume_balance_and_periodic_cycle(chamber: LeftVentricle, *, dynamic: bool) -> None:
    heart = _heart(chamber, dynamic=dynamic)
    period = chamber.activation.period
    timestep = 0.002
    first_cycle = list(heart.solve(INITIAL, end_time=period, timestep=timestep))
    first_end = first_cycle[-1]
    last = first_end
    for state in heart.solve(first_end, end_time=19 * period, timestep=timestep):
        last = state
    cycle = list(heart.solve(last, end_time=20 * period, timestep=timestep))

    mitral_volume = fsum((b.time - a.time) * b.mitral.flow for a, b in pairwise(cycle))
    aortic_volume = fsum((b.time - a.time) * b.aortic.flow for a, b in pairwise(cycle))
    end = cycle[-1]
    assert abs(end.volume - last.volume) < abs(first_end.volume - INITIAL.volume)
    assert mitral_volume > 0
    assert aortic_volume > 0
    assert mitral_volume - aortic_volume == pytest.approx(end.volume - last.volume, abs=1e-15)
    assert mitral_volume == pytest.approx(aortic_volume, rel=0, abs=0.01e-6)
    assert end.capacitor_pressure == pytest.approx(last.capacitor_pressure, rel=0, abs=1)
    assert end.aortic.opening == pytest.approx(last.aortic.opening, rel=0, abs=1e-3)
    assert end.mitral.opening == pytest.approx(last.mitral.opening, rel=0, abs=1e-3)
    stdout.write(
        f'{type(heart.aortic_valve).__name__} beat 20: '
        f'mitral {mitral_volume * 1e6:.3f} mL, aortic {aortic_volume * 1e6:.3f} mL\n'
    )


def _half_open_crossings(samples: Iterable[tuple[float, float]]) -> list[float]:
    crossings = []
    for (start, opening_before), (end, opening_after) in pairwise(samples):
        left = opening_before - 0.5
        right = opening_after - 0.5
        if (left < 0 <= right) or (right < 0 <= left):
            crossings.append(start + (end - start) * left / (left - right))
    return crossings


@pytest.mark.parametrize(
    'valve', [lambda state: state.aortic, lambda state: state.mitral], ids=['aortic', 'mitral']
)
def test_dynamic_opening_and_closure_times_refine(
    chamber: LeftVentricle, valve: Callable[[LumpedHeartState], ValveState]
) -> None:
    heart = _heart(chamber, dynamic=True)
    period = chamber.activation.period
    events = [
        _half_open_crossings(
            (state.time, valve(state).opening)
            for state in heart.solve(INITIAL, end_time=period, timestep=dt)
        )
        for dt in (0.004, 0.002, 0.001, 0.00025)
    ]
    for opening, closure in events:
        assert 0 < opening < closure < period
    for coarse, finer, fine, reference in zip(*events, strict=True):
        assert abs(coarse - reference) > abs(finer - reference) > abs(fine - reference), events
        assert fine == pytest.approx(reference, rel=0, abs=0.002)
    stdout.write(f'First-beat half-opening times on the 0.25 ms grid: {events[-1]} s\n')

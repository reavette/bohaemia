"""Lumped ventricular filling and ejection against a Windkessel load."""

from dataclasses import dataclass, field
from math import fsum
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.discretisation._quadratic import THIRD_ORDER
from bohaemia.discretisation._runge_kutta import (
    ARK3,
    SSPRK3,
    TimeKnots,
    accept_step,
)
from bohaemia.discretisation._runge_kutta import (
    step as runge_kutta_step,
)
from bohaemia.heart.valves import (
    MynardValve,
    ValveRates,
    ValveStage,
    ValveState,
    predict_valve,
    stiff_valve_state,
    valve_stage,
)

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Sequence
    from typing import Literal

    from bohaemia.boundary_conditions import WindkesselOutlet
    from bohaemia.heart.left_ventricle import LeftVentricle
    from bohaemia.heart.valves import CardiacValve


@dataclass(frozen=True, slots=True)
class LumpedHeartState:
    """Chamber volume in m³, capacitor pressure in Pa and valve states at time in seconds."""

    time: float
    volume: float
    capacitor_pressure: float
    mitral: ValveState = field(default_factory=ValveState)
    aortic: ValveState = field(default_factory=ValveState)

    def __post_init__(self) -> None:
        """Require a finite chamber and load state with positive volume."""
        require_finite(time=self.time, capacitor_pressure=self.capacitor_pressure)
        require_finite(volume=self.volume, positive=True)


class _Rates(NamedTuple):
    volume: float = 0.0
    pressure: float = 0.0
    mitral: ValveRates = ValveRates()
    aortic: ValveRates = ValveRates()


@dataclass(frozen=True, slots=True)
class LumpedLeftHeart:
    """Left ventricle and two valves with prescribed atrial pressure and an RCR load."""

    ventricle: LeftVentricle
    mitral_valve: CardiacValve
    aortic_valve: CardiacValve
    load: WindkesselOutlet
    atrial_pressure: Callable[[float], float]
    accuracy_order: Literal[1, 3] = THIRD_ORDER
    atrial_knots: TimeKnots | None = None

    def __post_init__(self) -> None:
        """Require one of the supported integration orders."""
        if type(self.accuracy_order) is not int or self.accuracy_order not in (1, THIRD_ORDER):
            msg = 'accuracy_order must be 1 or 3'
            raise ValueError(msg)

    def step(self, state: LumpedHeartState, *, end_time: float) -> LumpedHeartState:
        """Advance the chamber and load to the requested end time."""
        require_finite(end_time=end_time)
        timestep = end_time - state.time
        require_finite(timestep=timestep, positive=True)
        if self.accuracy_order != 1:
            return self._advance_third(state, end_time)
        ventricular_pressure = self.ventricle.pressure(state.time, state.volume)
        mitral = self.mitral_valve.advance(
            state.mitral,
            pressure_drop=self.atrial_pressure(state.time) - ventricular_pressure,
            timestep=timestep,
        )
        offset, resistance = self.load.pressure_coefficients(
            state.capacitor_pressure, timestep=timestep
        )
        aortic = self.aortic_valve.advance(
            state.aortic,
            pressure_drop=ventricular_pressure - offset,
            series_resistance=self.load.proximal_resistance + resistance,
            timestep=timestep,
        )
        return LumpedHeartState(
            time=end_time,
            volume=state.volume + timestep * (mitral.flow - aortic.flow),
            capacitor_pressure=offset + resistance * aortic.flow,
            mitral=mitral,
            aortic=aortic,
        )

    def _valves(self, stage: LumpedHeartState, diagonal: float) -> tuple[ValveStage, ValveStage]:
        pressure = self.ventricle.pressure(stage.time, stage.volume)
        mitral = valve_stage(
            self.mitral_valve, stage.mitral, self.atrial_pressure(stage.time) - pressure, diagonal
        )
        aortic = valve_stage(
            self.aortic_valve,
            stage.aortic,
            pressure - stage.capacitor_pressure,
            diagonal,
            series_resistance=self.load.proximal_resistance,
        )
        return mitral, aortic

    def _surfaces(self, state: LumpedHeartState) -> tuple[float, ...]:
        return tuple(
            surface
            for valve, stage in zip(
                (self.mitral_valve, self.aortic_valve), self._valves(state, 0), strict=True
            )
            for surface in (
                (stage.pressure_drop, stage.state.opening - 0.5)
                if isinstance(valve, MynardValve)
                else (stage.pressure_drop,)
            )
        )

    def _evaluate(
        self, stage: LumpedHeartState, diagonal: float
    ) -> tuple[_Rates, _Rates, tuple[ValveState, ValveState]]:
        mitral, aortic = self._valves(stage, diagonal)
        return (
            _Rates(
                mitral.state.flow - aortic.state.flow,
                self.load.pressure_rate(stage.capacitor_pressure, aortic.state.flow),
                ValveRates(opening=mitral.rates.opening),
                ValveRates(opening=aortic.rates.opening),
            ),
            _Rates(
                mitral=ValveRates(flow=mitral.rates.flow), aortic=ValveRates(flow=aortic.rates.flow)
            ),
            (mitral.state, aortic.state),
        )

    def _trial(self, before: LumpedHeartState, end: float) -> LumpedHeartState:
        def predict(time: float, terms: Sequence[tuple[float, _Rates]]) -> LumpedHeartState:
            return LumpedHeartState(
                time,
                before.volume + fsum(scale * rate.volume for scale, rate in terms),
                before.capacitor_pressure + fsum(scale * rate.pressure for scale, rate in terms),
                predict_valve(
                    self.mitral_valve,
                    before.mitral,
                    ((scale, rate.mitral) for scale, rate in terms),
                ),
                predict_valve(
                    self.aortic_valve,
                    before.aortic,
                    ((scale, rate.aortic) for scale, rate in terms),
                ),
            )

        stiff = isinstance(self.mitral_valve, MynardValve) or isinstance(
            self.aortic_valve, MynardValve
        )
        final, stages = runge_kutta_step(
            ARK3 if stiff else SSPRK3, (before.time, end), predict, self._evaluate
        )
        mitral_flow, aortic_flow = stages[-1][1]
        final = LumpedHeartState(
            final.time,
            final.volume,
            final.capacitor_pressure,
            stiff_valve_state(self.mitral_valve, final.mitral, mitral_flow),
            stiff_valve_state(self.aortic_valve, final.aortic, aortic_flow),
        )
        mitral, aortic = self._valves(final, 0)
        return LumpedHeartState(
            final.time, final.volume, final.capacitor_pressure, mitral.state, aortic.state
        )

    def _advance_third(self, before: LumpedHeartState, end: float) -> LumpedHeartState:
        while before.time < end:
            before = self._limited_third_step(before, end)
        return before

    def _limited_third_step(self, before: LumpedHeartState, end: float) -> LumpedHeartState:
        activation = TimeKnots((0,), self.ventricle.activation.period)
        low, high = sorted((self.load.proximal_resistance, self.load.distal_resistance))
        load_limit = self.load.compliance * low / (1 + low / high)
        target = min(end, before.time + load_limit, activation.next_after(before.time))
        if self.atrial_knots is not None:
            target = min(target, self.atrial_knots.next_after(before.time))
        if target <= before.time:
            msg = f'load timestep cannot advance time at t={before.time:g}'
            raise ValueError(msg)
        return accept_step(
            before.time,
            target,
            lambda time: self._trial(before, time),
            self._surfaces,
            self._surfaces(before),
        )

    def solve(
        self, initial: LumpedHeartState, *, end_time: float, timestep: float
    ) -> Iterator[LumpedHeartState]:
        """Yield the initial state and each accepted step, landing at the requested time."""
        require_finite(end_time=end_time)
        require_finite(timestep=timestep, positive=True)
        if end_time < initial.time:
            msg = 'end_time must be at or after the initial time'
            raise ValueError(msg)

        state = initial
        yield state
        while state.time < end_time:
            target = min(end_time, state.time + timestep)
            if self.accuracy_order == THIRD_ORDER:
                state = self._limited_third_step(state, target)
            else:
                state = self.step(state, end_time=target)
            yield state

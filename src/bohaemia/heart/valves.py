"""Ideal and pressure-driven lumped cardiac valves."""

from dataclasses import dataclass
from math import exp, expm1, fsum, hypot, sqrt
from typing import TYPE_CHECKING, NamedTuple

if TYPE_CHECKING:
    from collections.abc import Iterable

from bohaemia._validation import require_finite

VALVE_EVENT_OPENING_FRACTION = 0.5


@dataclass(frozen=True, slots=True)
class ValveState:
    """Valve opening fraction and signed downstream flow in m³/s."""

    opening: float = 0.0
    flow: float = 0.0

    def __post_init__(self) -> None:
        """Require a finite flow and an opening in the closed unit interval."""
        require_finite(opening=self.opening, flow=self.flow)
        if not 0 <= self.opening <= 1:
            msg = 'opening must be between 0 and 1'
            raise ValueError(msg)


def _validate_drive(pressure_drop: float, series_resistance: float) -> None:
    require_finite(pressure_drop=pressure_drop, series_resistance=series_resistance)
    if series_resistance < 0:
        msg = 'series_resistance must be non-negative'
        raise ValueError(msg)


@dataclass(frozen=True, slots=True)
class IdealValve:
    """One-way pressure-driven valve with resistance in Pa·s/m³."""

    resistance: float

    def __post_init__(self) -> None:
        """Require positive finite resistance."""
        require_finite(resistance=self.resistance, positive=True)

    def advance(
        self,
        _state: ValveState,
        *,
        pressure_drop: float,
        timestep: float,
        series_resistance: float = 0.0,
    ) -> ValveState:
        """Return the valve state at the specified zero-flow pressure drop in Pa."""
        require_finite(timestep=timestep, positive=True)
        flow = self.flow_at_pressure(pressure_drop, series_resistance=series_resistance)
        return ValveState(float(pressure_drop > 0), flow)

    def flow_at_pressure(self, pressure_drop: float, *, series_resistance: float = 0.0) -> float:
        """Return one-way flow at a pressure drop in Pa and any series resistance."""
        _validate_drive(pressure_drop, series_resistance)
        return max(0.0, pressure_drop) / (self.resistance + series_resistance)


@dataclass(frozen=True, slots=True)
class MynardValve:
    """Pressure-driven valve opening and signed inertial flow with zero pressure thresholds.

    Areas use m², effective length uses m, density uses kg/m³ and the
    opening and closing rate coefficients use Pa⁻¹·s⁻¹.
    """

    minimum_area: float
    maximum_area: float
    effective_length: float
    density: float
    opening_rate: float
    closing_rate: float

    def __post_init__(self) -> None:
        """Validate the valve geometry and rate coefficients."""
        require_finite(
            maximum_area=self.maximum_area,
            effective_length=self.effective_length,
            density=self.density,
            opening_rate=self.opening_rate,
            closing_rate=self.closing_rate,
            positive=True,
        )
        require_finite(minimum_area=self.minimum_area)
        if not 0 <= self.minimum_area <= self.maximum_area:
            msg = 'minimum_area must be between zero and maximum_area'
            raise ValueError(msg)

    def advance(
        self,
        state: ValveState,
        *,
        pressure_drop: float,
        timestep: float,
        series_resistance: float = 0.0,
    ) -> ValveState:
        """Advance opening at the previous flow, then advance flow by backward Euler.

        The pressure_drop in Pa is the drop at zero flow. The series resistance in
        Pa·s/m³ accounts for the flow-dependent part of the pressure downstream.
        """
        driving_drop = pressure_drop - series_resistance * state.flow
        opening = self.opening_after_step(state, pressure_drop=driving_drop, timestep=timestep)
        flow = self.flow_after_step(
            ValveState(opening, state.flow),
            pressure_drop=pressure_drop,
            series_resistance=series_resistance,
            timestep=timestep,
        )
        return ValveState(opening, flow)

    def opening_after_step(
        self, state: ValveState, *, pressure_drop: float, timestep: float
    ) -> float:
        """Advance the opening fraction at constant transvalvular pressure drop."""
        require_finite(pressure_drop=pressure_drop)
        require_finite(timestep=timestep, positive=True)
        if pressure_drop >= 0:
            change = -expm1(-self.opening_rate * pressure_drop * timestep)
            return state.opening + (1 - state.opening) * change
        return state.opening * exp(self.closing_rate * pressure_drop * timestep)

    def flow_after_step(
        self,
        state: ValveState,
        *,
        pressure_drop: float,
        timestep: float,
        series_resistance: float = 0.0,
    ) -> float:
        """Use backward Euler for flow with the opening in state held fixed."""
        _validate_drive(pressure_drop, series_resistance)
        require_finite(timestep=timestep, positive=True)
        area = self.area(state)
        if not area:
            return 0.0

        # Multiply the backward Euler flow equation by area before solving its
        # signed quadratic. The resulting coefficients stay finite near closure.
        inertance = self.density * self.effective_length / timestep
        drive = pressure_drop * area + inertance * state.flow
        half_linear = (inertance + series_resistance * area) / 2
        quadratic = sqrt(self.density / 2) * (sqrt(abs(drive)) / sqrt(area))
        divisor = half_linear + hypot(half_linear, quadratic)
        require_finite(valve_divisor=divisor, positive=True)
        return drive / divisor

    def area(self, state: ValveState) -> float:
        """Return the effective opening area in square metres."""
        return self.minimum_area + (self.maximum_area - self.minimum_area) * state.opening

    def gate_rate(self, state: ValveState, pressure_drop: float) -> float:
        """Return the opening fraction derivative in inverse seconds."""
        if pressure_drop >= 0:
            return (1 - state.opening) * self.opening_rate * pressure_drop
        return state.opening * self.closing_rate * pressure_drop

    def stage_flow_rate(self, state: ValveState, pressure_drop: float) -> float:
        """Return the signed flow derivative at the actual pressure drop."""
        area = self.area(state)
        if not area:
            return 0.0
        velocity = state.flow / area
        return (pressure_drop / self.density - velocity * abs(velocity) / 2) * (
            area / self.effective_length
        )

    def resolve_stage(
        self,
        predictor: ValveState,
        pressure_drop: float,
        diagonal: float,
        *,
        series_resistance: float = 0.0,
    ) -> ValveState:
        """Resolve the inertial flow while holding the explicit stage opening fixed."""
        if not self.area(predictor):
            return ValveState(predictor.opening, 0.0)
        flow = predictor.flow
        if diagonal:
            flow = self.flow_after_step(
                predictor,
                pressure_drop=pressure_drop,
                timestep=diagonal,
                series_resistance=series_resistance,
            )
        return ValveState(predictor.opening, flow)


type CardiacValve = IdealValve | MynardValve


class ValveRates(NamedTuple):
    """Opening and flow derivatives."""

    opening: float = 0.0
    flow: float = 0.0


class ValveStage(NamedTuple):
    """Resolved valve, rates and pressure drop at a Runge-Kutta stage."""

    state: ValveState
    rates: ValveRates
    pressure_drop: float


def predict_valve(
    valve: CardiacValve | None, state: ValveState, terms: Iterable[tuple[float, ValveRates]]
) -> ValveState:
    """Combine Runge-Kutta derivatives for the valve's differential variables."""
    if not isinstance(valve, MynardValve):
        return state
    terms = tuple(terms)
    opening = state.opening + fsum(scale * rate.opening for scale, rate in terms)
    flow = state.flow + fsum(scale * rate.flow for scale, rate in terms)
    require_finite(opening=opening)
    # Negative stage weights can take a predictor outside the opening interval
    # while a switch from a fully open or closed valve is being bracketed.
    predicted = ValveState(min(1.0, max(0.0, opening)), flow)
    return predicted if valve.area(predicted) else ValveState(predicted.opening, 0.0)


def stiff_valve_state(
    valve: CardiacValve | None, predicted: ValveState, stage: ValveState
) -> ValveState:
    """Combine the explicit opening with the stiffly accurate final flow."""
    if isinstance(valve, MynardValve):
        return ValveState(predicted.opening, stage.flow if valve.area(predicted) else 0.0)
    return predicted


def valve_stage(
    valve: CardiacValve,
    state: ValveState,
    pressure_drop: float,
    diagonal: float,
    *,
    series_resistance: float = 0.0,
) -> ValveStage:
    """Resolve a valve with a prescribed upstream pressure and a resistive load."""
    if isinstance(valve, IdealValve):
        flow = valve.flow_at_pressure(pressure_drop, series_resistance=series_resistance)
        return ValveStage(ValveState(float(flow > 0), flow), ValveRates(), pressure_drop)
    resolved = valve.resolve_stage(
        state, pressure_drop, diagonal, series_resistance=series_resistance
    )
    drop = pressure_drop - series_resistance * resolved.flow
    return ValveStage(
        resolved,
        ValveRates(valve.gate_rate(resolved, drop), valve.stage_flow_rate(resolved, drop)),
        drop,
    )

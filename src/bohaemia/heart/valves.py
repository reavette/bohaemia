"""Ideal and pressure-driven lumped cardiac valves."""

from dataclasses import dataclass
from math import exp, expm1, hypot, sqrt

from bohaemia._validation import require_finite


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
        area = self.minimum_area + (self.maximum_area - self.minimum_area) * state.opening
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


type CardiacValve = IdealValve | MynardValve

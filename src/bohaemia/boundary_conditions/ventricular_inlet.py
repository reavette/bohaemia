"""Couple left ventricular ejection to a subcritical aortic inlet."""

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.boundary_conditions._subcritical import solve_boundary_state
from bohaemia.boundary_conditions.inlet import prescribed_inlet_state
from bohaemia.heart.valves import IdealValve, ValveRates, ValveStage, ValveState, valve_stage
from bohaemia.vessel import VesselEnd, VesselState

if TYPE_CHECKING:
    from collections.abc import Callable

    from bohaemia.boundary_conditions.junctions import JunctionEndpoint
    from bohaemia.discretisation._runge_kutta import TimeKnots
    from bohaemia.heart import LeftVentricle
    from bohaemia.heart.valves import CardiacValve


@dataclass(frozen=True, slots=True)
class VentricularInletState:
    """Chamber volume in m³ and mitral and aortic valve states."""

    volume: float
    mitral: ValveState = field(default_factory=ValveState)
    aortic: ValveState = field(default_factory=ValveState)

    def __post_init__(self) -> None:
        """Require positive finite ventricular volume."""
        require_finite(volume=self.volume, positive=True)


class VentricularStage(NamedTuple):
    """Vessel boundary and both valves resolved at the same stage time."""

    boundary: VesselState
    mitral: ValveStage
    aortic: ValveStage


def _valve_boundary(
    endpoint: JunctionEndpoint,
    ventricular_pressure: float,
    valve_flow: Callable[[float], float],
) -> VesselState:
    wall = endpoint.operator.wall

    def residual(state: VesselState) -> float:
        return state.flow - valve_flow(ventricular_pressure - wall.pressure(state.area))

    state = solve_boundary_state(wall, endpoint.state, VesselEnd.INLET, residual)
    if valve_flow(ventricular_pressure - wall.pressure(state.area)) == 0:
        return VesselState(state.area, 0.0)
    return state


@dataclass(frozen=True, slots=True)
class VentricularInlet:
    """Left ventricle with prescribed atrial pressure and a valve at the aortic root."""

    ventricle: LeftVentricle
    mitral_valve: CardiacValve
    aortic_valve: CardiacValve
    atrial_pressure: Callable[[float], float]
    atrial_knots: TimeKnots | None = None

    def stage(
        self, endpoint: JunctionEndpoint, state: VentricularInletState, time: float, diagonal: float
    ) -> VentricularStage:
        """Resolve the characteristic boundary and both valve flows for a stage."""
        pressure = self.ventricle.pressure(time, state.volume)
        mitral = valve_stage(
            self.mitral_valve, state.mitral, self.atrial_pressure(time) - pressure, diagonal
        )
        valve = self.aortic_valve
        wall = endpoint.operator.wall
        if isinstance(valve, IdealValve):
            boundary = _valve_boundary(endpoint, pressure, valve.flow_at_pressure)
            drop = pressure - wall.pressure(boundary.area)
            flow = valve.flow_at_pressure(drop)
            boundary = VesselState(boundary.area, flow)
            aortic = ValveStage(
                ValveState(float(flow > 0), flow),
                ValveRates(),
                drop,
            )
        else:
            if diagonal and valve.area(state.aortic):
                boundary = _valve_boundary(
                    endpoint,
                    pressure,
                    lambda drop: valve.resolve_stage(state.aortic, drop, diagonal).flow,
                )
            else:
                flow = state.aortic.flow if valve.area(state.aortic) else 0.0
                boundary = prescribed_inlet_state(wall, endpoint.state, flow=flow)
            drop = pressure - wall.pressure(boundary.area)
            # The characteristic solve determines area. Its absolute root
            # tolerance can exceed the flow through a nearly sealed valve.
            # Use the valve equation for both the inertial rate and mass flux.
            resolved = valve.resolve_stage(state.aortic, drop, diagonal)
            boundary = VesselState(boundary.area, resolved.flow)
            aortic = ValveStage(
                resolved,
                ValveRates(valve.gate_rate(resolved, drop), valve.stage_flow_rate(resolved, drop)),
                drop,
            )
        return VentricularStage(boundary, mitral, aortic)

    def step(
        self,
        endpoint: JunctionEndpoint,
        state: VentricularInletState,
        *,
        time: float,
        timestep: float,
    ) -> tuple[VesselState, VentricularInletState]:
        """Return the vessel-end state and advance the chamber with the same aortic flow."""
        if endpoint.end is not VesselEnd.INLET:
            msg = 'ventricular boundary requires a vessel inlet'
            raise ValueError(msg)
        pressure = self.ventricle.pressure(time, state.volume)
        mitral = self.mitral_valve.advance(
            state.mitral, pressure_drop=self.atrial_pressure(time) - pressure, timestep=timestep
        )
        boundary, aortic = self._aortic_step(endpoint, state.aortic, pressure, timestep)
        volume = state.volume + timestep * (mitral.flow - aortic.flow)
        return boundary, VentricularInletState(volume=volume, mitral=mitral, aortic=aortic)

    def _aortic_step(
        self, endpoint: JunctionEndpoint, state: ValveState, pressure: float, timestep: float
    ) -> tuple[VesselState, ValveState]:
        valve = self.aortic_valve
        if isinstance(valve, IdealValve):
            boundary = _valve_boundary(endpoint, pressure, valve.flow_at_pressure)
            return boundary, ValveState(float(boundary.flow > 0), boundary.flow)

        predictor = _valve_boundary(
            endpoint,
            pressure,
            lambda drop: valve.flow_after_step(state, pressure_drop=drop, timestep=timestep),
        )
        drop = pressure - endpoint.operator.wall.pressure(predictor.area)
        opening = valve.opening_after_step(state, pressure_drop=drop, timestep=timestep)
        if opening == state.opening:
            return predictor, ValveState(opening, predictor.flow)

        updated_gate = ValveState(opening, state.flow)
        boundary = _valve_boundary(
            endpoint,
            pressure,
            lambda drop: valve.flow_after_step(updated_gate, pressure_drop=drop, timestep=timestep),
        )
        return boundary, ValveState(opening, boundary.flow)

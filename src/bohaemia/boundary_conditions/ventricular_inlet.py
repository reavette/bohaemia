"""Couple left ventricular ejection to a subcritical aortic inlet."""

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.boundary_conditions._subcritical import pressure_flow_state, solve_boundary_state
from bohaemia.boundary_conditions.inlet import prescribed_inlet_state
from bohaemia.discretisation._runge_kutta import TimeKnots
from bohaemia.heart.reymond import ReymondVentricle
from bohaemia.heart.valves import IdealValve, ValveRates, ValveStage, ValveState, valve_stage
from bohaemia.vessel import VesselEnd, VesselState

if TYPE_CHECKING:
    from collections.abc import Callable

    from bohaemia.boundary_conditions.junctions import JunctionEndpoint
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

    ventricle: LeftVentricle | ReymondVentricle
    mitral_valve: CardiacValve
    aortic_valve: CardiacValve | None
    atrial_pressure: Callable[[float], float]
    atrial_knots: TimeKnots | None = None
    elastance_knots: TimeKnots | None = None

    def __post_init__(self) -> None:
        """Require a valve in the standard model and embedded resistance in Reymond's."""
        if (self.aortic_valve is None) != isinstance(self.ventricle, ReymondVentricle):
            msg = 'only a Reymond ventricle uses an aortic diode without a separate valve'
            raise ValueError(msg)

    @property
    def activation_knots(self) -> TimeKnots | None:
        """Return the activation breakpoints to include on the time grid."""
        if isinstance(self.ventricle, ReymondVentricle):
            return self.elastance_knots
        return TimeKnots((0,), self.ventricle.activation.period)

    def reported_pressure(self, time: float, volume: float, ejection_flow: float) -> float:
        """Return ventricular pressure after the model's internal ejection loss."""
        if isinstance(self.ventricle, ReymondVentricle):
            pressure, resistance = self.ventricle.pressure_drop_coefficients(time, volume)
            return pressure - resistance * ejection_flow
        return self.ventricle.pressure(time, volume)

    def _standard_aortic_valve(self) -> CardiacValve:
        valve = self.aortic_valve
        if valve is None:
            msg = 'standard ventricular coupling requires an aortic valve'
            raise ValueError(msg)
        return valve

    def resolve_mitral(
        self, state: VentricularInletState, time: float, pressure: float, diagonal: float = 0.0
    ) -> ValveStage:
        """Resolve the same filling law for integration and instantaneous samples."""
        model = self.ventricle
        if isinstance(model, ReymondVentricle):
            drop = model.filling_pressure - pressure
            flow = max(0.0, drop / model.filling_resistance)
            return ValveStage(ValveState(float(flow > 0), flow), ValveRates(), drop)
        return valve_stage(
            self.mitral_valve, state.mitral, self.atrial_pressure(time) - pressure, diagonal
        )

    def _reymond_stage(
        self,
        endpoint: JunctionEndpoint,
        model: ReymondVentricle,
        time: float,
        state: VentricularInletState,
    ) -> VentricularStage:
        pressure, resistance = model.pressure_drop_coefficients(time, state.volume)
        wall = endpoint.operator.wall
        closed = prescribed_inlet_state(wall, endpoint.state, flow=0.0)
        driving_drop = pressure - wall.pressure(closed.area)
        boundary = closed
        if driving_drop > 0:
            boundary = pressure_flow_state(
                wall, endpoint.state, VesselEnd.INLET, pressure, resistance
            )
        mitral = self.resolve_mitral(state, time, pressure)
        aortic = ValveStage(
            ValveState(float(boundary.flow > 0), boundary.flow), ValveRates(), driving_drop
        )
        return VentricularStage(boundary, mitral, aortic)

    def stage(
        self, endpoint: JunctionEndpoint, state: VentricularInletState, time: float, diagonal: float
    ) -> VentricularStage:
        """Resolve the characteristic boundary and both valve flows for a stage."""
        if isinstance(self.ventricle, ReymondVentricle):
            return self._reymond_stage(endpoint, self.ventricle, time, state)
        pressure = self.ventricle.pressure(time, state.volume)
        mitral = self.resolve_mitral(state, time, pressure, diagonal)
        valve = self._standard_aortic_valve()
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
        if isinstance(self.ventricle, ReymondVentricle):
            stage = self._reymond_stage(endpoint, self.ventricle, time, state)
            mitral, aortic = stage.mitral.state, stage.aortic.state
            volume = state.volume + timestep * (mitral.flow - aortic.flow)
            return stage.boundary, VentricularInletState(volume, mitral, aortic)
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
        valve = self._standard_aortic_valve()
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

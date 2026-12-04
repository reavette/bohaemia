"""Lumped ventricular filling and ejection against a Windkessel load."""

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.heart.valves import ValveState

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator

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


@dataclass(frozen=True, slots=True)
class LumpedLeftHeart:
    """Left ventricle and two valves with prescribed atrial pressure and an RCR load."""

    ventricle: LeftVentricle
    mitral_valve: CardiacValve
    aortic_valve: CardiacValve
    load: WindkesselOutlet
    atrial_pressure: Callable[[float], float]

    def step(self, state: LumpedHeartState, *, end_time: float) -> LumpedHeartState:
        """Advance one step, using the returned valve flows throughout that step."""
        require_finite(end_time=end_time)
        timestep = end_time - state.time
        require_finite(timestep=timestep, positive=True)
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
            state = self.step(state, end_time=min(end_time, state.time + timestep))
            yield state

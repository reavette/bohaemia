"""Characteristic relations for inviscid flow in a uniform elastic vessel."""

from dataclasses import dataclass
from enum import Enum
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.vessel.state import VesselState

if TYPE_CHECKING:
    from bohaemia.vessel.wall import ExponentialWaveSpeedWallLaw


class VesselEnd(Enum):
    """Inlet and outlet of a vessel oriented in positive x."""

    INLET = 'inlet'
    OUTLET = 'outlet'


class CharacteristicPair(NamedTuple):
    """Values in m/s for the C+ and C- characteristic families, in that order."""

    plus: float
    minus: float


@dataclass(frozen=True, slots=True)
class ElasticCharacteristics:
    """Characteristic relations for a wall law and a reference velocity in m/s."""

    wall: ExponentialWaveSpeedWallLaw
    reference_velocity: float = 0.0

    def __post_init__(self) -> None:
        """Require a finite reference velocity."""
        require_finite(reference_velocity=self.reference_velocity)

    def speeds(self, state: VesselState) -> CharacteristicPair:
        """Return the C+ and C- propagation speeds u + c and u - c."""
        velocity = state.velocity
        wave_speed = self.wall.wave_speed(state.area)
        return CharacteristicPair(velocity + wave_speed, velocity - wave_speed)

    def invariants(self, state: VesselState) -> CharacteristicPair:
        """Return the Riemann invariants relative to the reference state."""
        velocity_offset = state.velocity - self.reference_velocity
        integral = self.wall.characteristic_integral(state.area)
        return CharacteristicPair(velocity_offset + integral, velocity_offset - integral)

    def state_from_invariants(self, invariants: CharacteristicPair) -> VesselState:
        """Recover cross-sectional area and signed volumetric flow."""
        plus_half = invariants.plus / 2
        minus_half = invariants.minus / 2
        area = self.wall.area_from_characteristic_integral(plus_half - minus_half)
        velocity = self.reference_velocity + (plus_half + minus_half)
        return VesselState(area=area, flow=area * velocity)

    def interior_invariant(self, state: VesselState, *, end: VesselEnd) -> float:
        """Return the invariant that reaches a subcritical end from the vessel interior."""
        if not isinstance(end, VesselEnd):
            msg = 'end must be a VesselEnd'
            raise TypeError(msg)

        speeds = self.speeds(state)
        if speeds.plus <= 0 or speeds.minus >= 0:
            msg = 'interior invariant selection requires subcritical flow'
            raise ValueError(msg)

        invariants = self.invariants(state)
        return invariants.minus if end is VesselEnd.INLET else invariants.plus

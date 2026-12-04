"""Conservative finite-volume discretisation for a uniform elastic vessel."""

from dataclasses import dataclass
from itertools import pairwise
from math import isfinite
from typing import TYPE_CHECKING, NamedTuple

if TYPE_CHECKING:
    from collections.abc import Sequence

    from bohaemia.state import VesselState
    from bohaemia.wall import ExponentialWaveSpeedWallLaw


class ConservedPair(NamedTuple):
    """Signed fluxes or time derivatives of area and volumetric flow, respectively."""

    area: float
    flow: float


@dataclass(frozen=True, slots=True)
class UniformGrid:
    """Cell geometry for a vessel of given length in metres."""

    length: float
    cell_count: int

    def __post_init__(self) -> None:
        """Require at least one cell with a representable positive width."""
        if not isfinite(self.length) or self.length <= 0:
            msg = 'length must be finite and positive'
            raise ValueError(msg)
        if isinstance(self.cell_count, bool) or not isinstance(self.cell_count, int):
            msg = 'cell_count must be an integer'
            raise TypeError(msg)
        if self.cell_count < 1 or self.cell_width == 0:
            msg = 'cell_count must give cells with a positive width'
            raise ValueError(msg)

    @property
    def cell_width(self) -> float:
        """Return the width of each cell in metres."""
        return self.length / self.cell_count

    @property
    def cell_centres(self) -> tuple[float, ...]:
        """Return the positions of the cell centres measured from the inlet."""
        width = self.cell_width
        return tuple((index + 0.5) * width for index in range(self.cell_count))


@dataclass(frozen=True, slots=True)
class ElasticFiniteVolume:
    """First-order Rusanov spatial operator for area and volumetric flow."""

    grid: UniformGrid
    wall: ExponentialWaveSpeedWallLaw

    def physical_flux(self, state: VesselState) -> ConservedPair:
        """Return the area flux Q and momentum flux Q²/A plus the pressure primitive."""
        pressure_flux = self.wall.pressure_flux_primitive(state.area)
        return ConservedPair(state.flow, state.flow * state.velocity + pressure_flux)

    def signal_speed(self, state: VesselState) -> float:
        """Return the maximum absolute characteristic speed in m/s."""
        return abs(state.velocity) + self.wall.wave_speed(state.area)

    def interface_flux(self, left: VesselState, right: VesselState) -> ConservedPair:
        """Return the Rusanov flux oriented downstream across an interface."""
        return self._rusanov_flux(left, right, self.physical_flux(left), self.physical_flux(right))

    def _rusanov_flux(
        self,
        left: VesselState,
        right: VesselState,
        left_flux: ConservedPair,
        right_flux: ConservedPair,
    ) -> ConservedPair:
        if left == right:
            return left_flux

        half_speed = max(self.signal_speed(left), self.signal_speed(right)) / 2
        return ConservedPair(
            left_flux.area / 2 + right_flux.area / 2 - half_speed * (right.area - left.area),
            left_flux.flow / 2 + right_flux.flow / 2 - half_speed * (right.flow - left.flow),
        )

    def residual(
        self,
        states: Sequence[VesselState],
        *,
        inlet_flux: ConservedPair,
        outlet_flux: ConservedPair,
    ) -> tuple[ConservedPair, ...]:
        """Return each cell's time derivative from downstream-oriented face fluxes."""
        if len(states) != self.grid.cell_count:
            msg = 'states must contain one entry per grid cell'
            raise ValueError(msg)
        if not all(isfinite(component) for component in (*inlet_flux, *outlet_flux)):
            msg = 'boundary fluxes must be finite'
            raise ValueError(msg)

        physical_fluxes = ((state, self.physical_flux(state)) for state in states)
        faces = [inlet_flux]
        faces.extend(
            self._rusanov_flux(left, right, left_flux, right_flux)
            for (left, left_flux), (right, right_flux) in pairwise(physical_fluxes)
        )
        faces.append(outlet_flux)
        width = self.grid.cell_width
        return tuple(
            ConservedPair((left.area - right.area) / width, (left.flow - right.flow) / width)
            for left, right in pairwise(faces)
        )

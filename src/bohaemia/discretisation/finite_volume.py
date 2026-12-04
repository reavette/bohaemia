"""Finite-volume discretisation for uniform and tapered elastic vessels."""

from dataclasses import dataclass, field
from itertools import pairwise
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.vessel.characteristics import VesselEnd
from bohaemia.vessel.state import VesselState

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence

    from bohaemia.vessel.wall import WallLaw


class ConservedPair(NamedTuple):
    """Signed fluxes or time derivatives of area and volumetric flow, respectively."""

    area: float
    flow: float


@dataclass(frozen=True, slots=True)
class BoundaryFluxes:
    """Inlet and outlet fluxes, both oriented downstream."""

    inlet: ConservedPair
    outlet: ConservedPair


def _physical_flux(state: VesselState, pressure_flux: float) -> ConservedPair:
    return ConservedPair(state.flow, state.flow * state.velocity + pressure_flux)


def _signal_speed(wall: WallLaw, state: VesselState) -> float:
    return abs(state.velocity) + wall.wave_speed(state.area)


def _rusanov_flux(
    wall: WallLaw,
    left: VesselState,
    right: VesselState,
    left_flux: ConservedPair,
    right_flux: ConservedPair,
) -> ConservedPair:
    if left == right:
        return left_flux

    half_speed = max(_signal_speed(wall, left), _signal_speed(wall, right)) / 2
    return ConservedPair(
        left_flux.area / 2 + right_flux.area / 2 - half_speed * (right.area - left.area),
        left_flux.flow / 2 + right_flux.flow / 2 - half_speed * (right.flow - left.flow),
    )


def _validate_residual_inputs(
    grid: UniformGrid,
    states: Sequence[VesselState],
    inlet_flux: ConservedPair,
    outlet_flux: ConservedPair,
) -> None:
    if len(states) != grid.cell_count:
        msg = 'states must contain one entry per grid cell'
        raise ValueError(msg)
    require_finite(
        inlet_area_flux=inlet_flux.area,
        inlet_momentum_flux=inlet_flux.flow,
        outlet_area_flux=outlet_flux.area,
        outlet_momentum_flux=outlet_flux.flow,
    )


@dataclass(frozen=True, slots=True)
class UniformGrid:
    """Cell geometry for a vessel of given length in metres."""

    length: float
    cell_count: int

    def __post_init__(self) -> None:
        """Require at least one cell with a representable positive width."""
        require_finite(length=self.length, positive=True)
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

    @property
    def face_positions(self) -> tuple[float, ...]:
        """Return the positions of the cell faces measured from the inlet in metres."""
        width = self.cell_width
        return (*(index * width for index in range(self.cell_count)), self.length)


@dataclass(frozen=True, slots=True)
class ElasticFiniteVolume:
    """First-order Rusanov spatial operator for area and volumetric flow."""

    grid: UniformGrid
    wall: WallLaw
    momentum_correction: float = 0.0

    @property
    def density(self) -> float:
        """Return the fluid density in kg/m³."""
        return self.wall.density

    def physical_flux(self, state: VesselState) -> ConservedPair:
        """Return the area flux Q and momentum flux Q²/A plus the pressure primitive."""
        return _physical_flux(
            state, self.wall.pressure_flux_primitive(state.area) + self.momentum_correction
        )

    def signal_speed(self, state: VesselState) -> float:
        """Return the maximum absolute characteristic speed in m/s."""
        return _signal_speed(self.wall, state)

    def cell_signal_speed(self, _index: int, state: VesselState) -> float:
        """Return the signal speed for any cell of the uniform vessel."""
        return self.signal_speed(state)

    def endpoint(
        self, _end: VesselEnd, state: VesselState
    ) -> tuple[ElasticFiniteVolume, VesselState]:
        """Use the same wall and cell state at either vessel boundary."""
        return self, state

    def interface_flux(self, left: VesselState, right: VesselState) -> ConservedPair:
        """Return the Rusanov flux oriented downstream across an interface."""
        return _rusanov_flux(
            self.wall, left, right, self.physical_flux(left), self.physical_flux(right)
        )

    def residual(
        self,
        states: Sequence[VesselState],
        *,
        inlet_flux: ConservedPair,
        outlet_flux: ConservedPair,
    ) -> tuple[ConservedPair, ...]:
        """Return each cell's time derivative from downstream-oriented face fluxes."""
        _validate_residual_inputs(self.grid, states, inlet_flux, outlet_flux)

        physical_fluxes = ((state, self.physical_flux(state)) for state in states)
        faces = [inlet_flux]
        faces.extend(
            _rusanov_flux(self.wall, left, right, left_flux, right_flux)
            for (left, left_flux), (right, right_flux) in pairwise(physical_fluxes)
        )
        faces.append(outlet_flux)
        width = self.grid.cell_width
        return tuple(
            ConservedPair((left.area - right.area) / width, (left.flow - right.flow) / width)
            for left, right in pairwise(faces)
        )


def _project_state(
    state: VesselState,
    cell_wall: WallLaw,
    face_wall: WallLaw,
    pressure: float,
) -> VesselState:
    if cell_wall == face_wall:
        return state
    return VesselState(face_wall.area(pressure), state.flow)


@dataclass(frozen=True, slots=True, init=False)
class TaperedElasticFiniteVolume:
    """First-order Rusanov operator with pressure reconstruction for a spatial wall profile."""

    grid: UniformGrid
    cell_walls: tuple[WallLaw, ...]
    _face_operators: tuple[ElasticFiniteVolume, ...]
    wall_at: Callable[[float], WallLaw] = field(repr=False, compare=False)

    def __init__(self, grid: UniformGrid, wall_at: Callable[[float], WallLaw]) -> None:
        """Sample the wall law at grid centres and faces in metres, with constant fluid density."""
        cells = tuple(wall_at(position) for position in grid.cell_centres)
        faces = tuple(ElasticFiniteVolume(grid, wall_at(x)) for x in grid.face_positions)
        densities = {wall.density for wall in cells} | {operator.wall.density for operator in faces}
        if len(densities) != 1:
            msg = 'the wall profile must use constant fluid density'
            raise ValueError(msg)
        object.__setattr__(self, 'grid', grid)
        object.__setattr__(self, 'cell_walls', cells)
        object.__setattr__(self, '_face_operators', faces)
        object.__setattr__(self, 'wall_at', wall_at)

    def face_operator(self, index: int) -> ElasticFiniteVolume:
        """Return the elastic operator at a face of the grid."""
        return self._face_operators[index]

    @property
    def density(self) -> float:
        """Return the fluid density in kg/m³, common to the entire profile."""
        return self.cell_walls[0].density

    def _reconstruct(self, index: int, state: VesselState) -> tuple[VesselState, VesselState]:
        wall = self.cell_walls[index]
        pressure = wall.pressure(state.area)
        return (
            _project_state(state, wall, self._face_operators[index].wall, pressure),
            _project_state(state, wall, self._face_operators[index + 1].wall, pressure),
        )

    def cell_signal_speed(self, index: int, state: VesselState) -> float:
        """Return the maximum signal speed at the cell centre and its reconstructed faces."""
        left, right = self._reconstruct(index, state)
        return max(
            _signal_speed(self.cell_walls[index], state),
            self._face_operators[index].signal_speed(left),
            self._face_operators[index + 1].signal_speed(right),
        )

    def endpoint(
        self, end: VesselEnd, state: VesselState
    ) -> tuple[ElasticFiniteVolume, VesselState]:
        """Return the local boundary operator and project the adjacent cell state to its face."""
        index = 0 if end is VesselEnd.INLET else -1
        operator = self._face_operators[index]
        wall = self.cell_walls[index]
        return operator, _project_state(state, wall, operator.wall, wall.pressure(state.area))

    def residual(
        self,
        states: Sequence[VesselState],
        *,
        inlet_flux: ConservedPair,
        outlet_flux: ConservedPair,
    ) -> tuple[ConservedPair, ...]:
        """Return flux differences with a cell-local source balance at constant pressure."""
        _validate_residual_inputs(self.grid, states, inlet_flux, outlet_flux)
        reconstructed = [self._reconstruct(index, state) for index, state in enumerate(states)]
        left_pressure_fluxes = []
        right_pressure_fluxes = []
        for index, (left, right) in enumerate(reconstructed):
            left_wall = self._face_operators[index].wall
            right_wall = self._face_operators[index + 1].wall
            left_pressure_fluxes.append(left_wall.pressure_flux_primitive(left.area))
            right_pressure_fluxes.append(right_wall.pressure_flux_primitive(right.area))

        faces = [inlet_flux]
        for index, ((_, left), (right, _)) in enumerate(pairwise(reconstructed)):
            faces.append(
                _rusanov_flux(
                    self._face_operators[index + 1].wall,
                    left,
                    right,
                    _physical_flux(left, right_pressure_fluxes[index]),
                    _physical_flux(right, left_pressure_fluxes[index + 1]),
                )
            )
        faces.append(outlet_flux)

        width = self.grid.cell_width
        # Integrate the source with each cell's pressure held fixed between its faces.
        return tuple(
            ConservedPair(
                (left.area - right.area) / width,
                ((left.flow - right.flow) + (right_pressure - left_pressure)) / width,
            )
            for (left, right), left_pressure, right_pressure in zip(
                pairwise(faces), left_pressure_fluxes, right_pressure_fluxes, strict=True
            )
        )


type ElasticOperator = ElasticFiniteVolume | TaperedElasticFiniteVolume

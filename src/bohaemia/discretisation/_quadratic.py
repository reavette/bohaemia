"""Third-order finite-volume reconstruction in smooth elastic vessels."""

from dataclasses import dataclass
from itertools import pairwise
from math import sqrt, ulp
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.discretisation.finite_volume import (
    ConservedPair,
    ElasticFiniteVolume,
    TaperedElasticFiniteVolume,
)
from bohaemia.vessel import VesselEnd, VesselState
from bohaemia.vessel.wall import ReymondElasticWallLaw

if TYPE_CHECKING:
    from collections.abc import Sequence

    from bohaemia.discretisation.finite_volume import BoundaryFluxes, ElasticOperator
    from bohaemia.vessel import FluidFriction
    from bohaemia.vessel.wall import WallLaw

_GAUSS = sqrt(3) / 6
QUADRATIC_MIN_CELLS = 3
THIRD_ORDER = 3
_EQUILIBRIUM_ITERATIONS = 8


def gauss_positions(centre: float, width: float) -> tuple[float, float]:
    """Return the two-point Gauss-Legendre locations in a cell."""
    offset = _GAUSS * width
    return centre - offset, centre + offset


class ReconstructedCell(NamedTuple):
    """States at the two faces and two Gauss points of a cell."""

    left: VesselState
    right: VesselState
    gauss: tuple[VesselState, VesselState]


def _evaluate(
    stencil: tuple[VesselState, VesselState, VesselState],
    position: float,
    area_means: tuple[float, float, float] | None = None,
    equilibrium_area: float = 0.0,
) -> VesselState:
    # The basis 1, x, x² - 1/12 makes the constant coefficient the middle cell average.
    left, middle, right = stencil
    lo, mean, hi = (left.area, middle.area, right.area) if area_means is None else area_means
    return VesselState(
        equilibrium_area + quadratic_value(lo, mean, hi, position),
        quadratic_value(left.flow, middle.flow, right.flow, position),
    )


def quadratic_value(left: float, mean: float, right: float, position: float) -> float:
    """Evaluate the conservative polynomial from three neighbouring cell means."""
    slope = position / 2
    curvature = (position * position - 1 / 12) / 2
    return mean + slope * (right - left) + curvature * ((left - mean) + (right - mean))


def _pressure_flux(wall: WallLaw, pressure: float) -> float:
    if isinstance(wall, ReymondElasticWallLaw):
        return wall.pressure_flux_at_pressure(pressure)
    return wall.pressure_flux_primitive(wall.area(pressure))


def _area_compliance(wall: WallLaw, pressure: float, area: float) -> float:
    if isinstance(wall, ReymondElasticWallLaw):
        return wall.material.compliance(pressure - wall.external_pressure)
    return 1 / wall.pressure_derivative(area)


class _Equilibrium(NamedTuple):
    pressure: float
    perturbations: tuple[float, ...]
    faces: tuple[float, ...]
    gauss: tuple[tuple[float, float], ...]


@dataclass(frozen=True, slots=True)
class _TaperCell:
    faces: tuple[WallLaw, WallLaw]
    centre: WallLaw
    gauss: tuple[WallLaw, WallLaw]

    def gauss_areas(self, pressure: float) -> tuple[float, float]:
        left, right = self.gauss
        return left.area(pressure), right.area(pressure)

    def equilibrium_pressure(self, area: float) -> float:
        """Invert the same cell-average quadrature used for initial pressure."""
        pressure = self.centre.pressure(area)
        left, right = self.gauss
        for _ in range(_EQUILIBRIUM_ITERATIONS):
            lo, hi = self.gauss_areas(pressure)
            difference = area - (lo / 2 + hi / 2)
            if abs(difference) <= 4 * ulp(area):
                return pressure
            derivative = (
                _area_compliance(left, pressure, lo) + _area_compliance(right, pressure, hi)
            ) / 2
            updated = pressure + difference / derivative
            if updated == pressure:
                return pressure
            pressure = updated
        msg = 'constant-pressure cell average did not converge'
        raise ValueError(msg)

    def source_integral(self, states: tuple[VesselState, VesselState]) -> float:
        # Differentiate the pressure-flux primitive in x at fixed pressure.
        # At the two Gauss points the quadratic interpolant's derivative is exact
        # for a cubic term as well, because 3*x² - 1/4 vanishes there.
        left, right = self.faces
        integral = 0.0
        for position, wall, state in zip((-_GAUSS, _GAUSS), self.gauss, states, strict=True):
            pressure = wall.pressure(state.area)
            lo = _pressure_flux(left, pressure)
            mid = _pressure_flux(self.centre, pressure)
            hi = _pressure_flux(right, pressure)
            integral += (hi - lo) + 4 * position * ((lo - mid) + (hi - mid))
        return integral / 2


@dataclass(frozen=True, slots=True, init=False)
class QuadraticFiniteVolume:
    """Conservative quadratic reconstruction with Gauss integration of smooth sources."""

    faces: tuple[ElasticFiniteVolume, ...]
    width: float
    taper: tuple[_TaperCell, ...]

    def __init__(
        self, operator: ElasticOperator, momentum_correction: Sequence[float] | None = None
    ) -> None:
        grid = operator.grid
        if grid.cell_count < QUADRATIC_MIN_CELLS:
            msg = 'third-order integration requires at least three cells per vessel'
            raise ValueError(msg)
        taper = ()
        if isinstance(operator, TaperedElasticFiniteVolume):
            faces = tuple(operator.face_operator(i) for i in range(grid.cell_count + 1))
            taper = tuple(
                _TaperCell(
                    (left.wall, right.wall),
                    wall,
                    _gauss_walls(operator, centre),
                )
                for (left, right), wall, centre in zip(
                    pairwise(faces), operator.cell_walls, grid.cell_centres, strict=True
                )
            )
        else:
            faces = (operator,) * (grid.cell_count + 1)
        if momentum_correction is not None:
            faces = tuple(
                ElasticFiniteVolume(grid, face.wall, correction)
                for face, correction in zip(faces, momentum_correction, strict=True)
            )
        object.__setattr__(self, 'faces', faces)
        object.__setattr__(self, 'width', grid.cell_width)
        object.__setattr__(self, 'taper', taper)

    def reconstruct(self, states: tuple[VesselState, ...]) -> tuple[ReconstructedCell, ...]:
        """Recover each cell's quadratic from three adjacent cell averages."""
        equilibrium = self._equilibrium(states)
        cells = []
        for index in range(len(states)):
            try:
                middle = min(max(index, 1), len(states) - 2)
                stencil = states[middle - 1], states[middle], states[middle + 1]
                offset = index - middle
                area_means = None
                left = right = lo = hi = 0.0
                if equilibrium is not None:
                    area_means = _perturbations(equilibrium, middle)
                    left, right = equilibrium.faces[index], equilibrium.faces[index + 1]
                    lo, hi = equilibrium.gauss[index]
                cells.append(
                    ReconstructedCell(
                        _evaluate(stencil, offset - 0.5, area_means, left),
                        _evaluate(stencil, offset + 0.5, area_means, right),
                        (
                            _evaluate(stencil, offset - _GAUSS, area_means, lo),
                            _evaluate(stencil, offset + _GAUSS, area_means, hi),
                        ),
                    )
                )
            except ValueError as error:
                msg = f'cell {index} quadratic reconstruction: {error}'
                raise ValueError(msg) from error
        return tuple(cells)

    def _equilibrium(self, states: tuple[VesselState, ...]) -> _Equilibrium | None:
        if not self.taper:
            return None
        # A single pressure defines the smooth stationary background across the vessel.
        # Reconstruct only the difference between the conserved state and this background.
        try:
            pressure = self.taper[0].equilibrium_pressure(states[0].area)
            gauss = tuple(cell.gauss_areas(pressure) for cell in self.taper)
            faces = tuple(face.wall.area(pressure) for face in self.faces)
            perturbations = tuple(
                state.area - (left / 2 + right / 2)
                for state, (left, right) in zip(states, gauss, strict=True)
            )
        except ArithmeticError, ValueError:
            # A single constant-pressure profile need not lie in every wall's domain.
            return None
        return _Equilibrium(pressure, perturbations, faces, gauss)

    def sample(
        self, states: tuple[VesselState, ...], index: int, position: float, wall: WallLaw
    ) -> VesselState:
        """Evaluate the same reconstruction at a probe in cell-relative coordinates."""
        middle = min(max(index, 1), len(states) - 2)
        stencil = states[middle - 1], states[middle], states[middle + 1]
        offset = index - middle + position
        equilibrium = self._equilibrium(states)
        if equilibrium is None:
            return _evaluate(stencil, offset)
        try:
            area = wall.area(equilibrium.pressure)
        except ArithmeticError, ValueError:
            return _evaluate(stencil, offset)
        return _evaluate(stencil, offset, _perturbations(equilibrium, middle), area)

    def endpoint(
        self, end: VesselEnd, cells: tuple[ReconstructedCell, ...]
    ) -> tuple[ElasticFiniteVolume, VesselState]:
        """Extrapolate the nearest cell polynomial to the physical boundary."""
        if end is VesselEnd.INLET:
            return self.faces[0], cells[0].left
        return self.faces[-1], cells[-1].right

    def explicit_timestep_limit(
        self,
        cells: tuple[ReconstructedCell, ...],
        friction: FluidFriction | None,
        *,
        cfl: float,
    ) -> float:
        """Bound the explicit step using face speeds and Gauss-point drag."""
        speed = max(
            max(left.signal_speed(cell.left), right.signal_speed(cell.right))
            for (left, right), cell in zip(pairwise(self.faces), cells, strict=True)
        )
        require_finite(signal_speed=speed, positive=True)
        rate = speed / self.width
        if friction is not None:
            density = self.faces[0].density
            smallest = min((state for cell in cells for state in cell.gauss), key=lambda s: s.area)
            rate = max(rate, friction.decay_rate(smallest, density))
        return cfl / rate

    def residual(
        self,
        cells: tuple[ReconstructedCell, ...],
        fluxes: BoundaryFluxes,
        friction: FluidFriction | None,
        wall_force: tuple[float, ...] | None = None,
    ) -> tuple[ConservedPair, ...]:
        """Integrate flux differences, taper and friction on the same stage state."""
        interfaces = [
            fluxes.inlet,
            *(
                face.interface_flux(left.right, right.left)
                for face, (left, right) in zip(self.faces[1:-1], pairwise(cells), strict=True)
            ),
            fluxes.outlet,
        ]
        density = self.faces[0].density
        residuals = []
        for index, ((left, right), cell) in enumerate(
            zip(pairwise(interfaces), cells, strict=True)
        ):
            geometric = self.taper[index].source_integral(cell.gauss) if self.taper else 0.0
            drag = 0.0
            if wall_force is not None:
                drag = wall_force[index]
            elif friction is not None:
                lo, hi = cell.gauss
                drag = (
                    friction.momentum_source(lo, density=density)
                    + friction.momentum_source(hi, density=density)
                ) / 2
            residuals.append(
                ConservedPair(
                    (left.area - right.area) / self.width,
                    (left.flow - right.flow + geometric) / self.width + drag,
                )
            )
        return tuple(residuals)


def _perturbations(equilibrium: _Equilibrium, middle: int) -> tuple[float, float, float]:
    values = equilibrium.perturbations
    return values[middle - 1], values[middle], values[middle + 1]


def _gauss_walls(operator: TaperedElasticFiniteVolume, centre: float) -> tuple[WallLaw, WallLaw]:
    left, right = gauss_positions(centre, operator.grid.cell_width)
    return operator.wall_at(left), operator.wall_at(right)


def constant_pressure_areas(
    operator: TaperedElasticFiniteVolume, pressure: float
) -> tuple[float, ...]:
    """Integrate the initial cell areas at constant pressure by Gauss quadrature."""
    return tuple(
        (left.area(pressure) + right.area(pressure)) / 2
        for centre in operator.grid.cell_centres
        for left, right in (_gauss_walls(operator, centre),)
    )

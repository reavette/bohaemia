"""Third-order finite-volume reconstruction in smooth elastic vessels."""

from dataclasses import dataclass
from itertools import pairwise
from math import sqrt
from typing import TYPE_CHECKING, NamedTuple

from bohaemia.discretisation.finite_volume import (
    ConservedPair,
    ElasticFiniteVolume,
    TaperedElasticFiniteVolume,
)
from bohaemia.vessel import VesselEnd, VesselState

if TYPE_CHECKING:
    from bohaemia.discretisation.finite_volume import BoundaryFluxes, ElasticOperator
    from bohaemia.vessel import FluidFriction
    from bohaemia.vessel.wall import WallLaw

_GAUSS = sqrt(3) / 6
QUADRATIC_MIN_CELLS = 3
THIRD_ORDER = 3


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
    stencil: tuple[VesselState, VesselState, VesselState], position: float
) -> VesselState:
    # The basis 1, x, x² - 1/12 makes the constant coefficient the middle cell average.
    left, middle, right = stencil
    slope = position / 2
    curvature = (position * position - 1 / 12) / 2
    return VesselState(
        middle.area
        + slope * (right.area - left.area)
        + curvature * ((left.area - middle.area) + (right.area - middle.area)),
        middle.flow
        + slope * (right.flow - left.flow)
        + curvature * ((left.flow - middle.flow) + (right.flow - middle.flow)),
    )


def _stencil(
    states: tuple[VesselState, ...], index: int
) -> tuple[tuple[VesselState, VesselState, VesselState], int]:
    middle = min(max(index, 1), len(states) - 2)
    return (states[middle - 1], states[middle], states[middle + 1]), index - middle


def sample_cell(states: tuple[VesselState, ...], index: int, position: float) -> VesselState:
    """Evaluate a cell polynomial at a position relative to its centre in cell widths."""
    stencil, offset = _stencil(states, index)
    return _evaluate(stencil, offset + position)


@dataclass(frozen=True, slots=True)
class _TaperCell:
    faces: tuple[WallLaw, WallLaw]
    centre: WallLaw
    gauss: tuple[WallLaw, WallLaw]

    def source_integral(self, states: tuple[VesselState, VesselState]) -> float:
        # Differentiate the pressure-flux primitive in x at fixed pressure.
        # At the two Gauss points the quadratic interpolant's derivative is exact
        # for a cubic term as well, because 3*x² - 1/4 vanishes there.
        left, right = self.faces
        integral = 0.0
        for position, wall, state in zip((-_GAUSS, _GAUSS), self.gauss, states, strict=True):
            pressure = wall.pressure(state.area)
            lo = left.pressure_flux_primitive(left.area(pressure))
            mid = self.centre.pressure_flux_primitive(self.centre.area(pressure))
            hi = right.pressure_flux_primitive(right.area(pressure))
            integral += (hi - lo) + 4 * position * ((lo - mid) + (hi - mid))
        return integral / 2


@dataclass(frozen=True, slots=True, init=False)
class QuadraticFiniteVolume:
    """Conservative quadratic reconstruction with Gauss integration of smooth sources."""

    faces: tuple[ElasticFiniteVolume, ...]
    width: float
    taper: tuple[_TaperCell, ...]

    def __init__(self, operator: ElasticOperator) -> None:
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
        object.__setattr__(self, 'faces', faces)
        object.__setattr__(self, 'width', grid.cell_width)
        object.__setattr__(self, 'taper', taper)

    def reconstruct(self, states: tuple[VesselState, ...]) -> tuple[ReconstructedCell, ...]:
        """Recover each cell's quadratic from three adjacent cell averages."""
        cells = []
        for index in range(len(states)):
            stencil, offset = _stencil(states, index)
            try:
                cells.append(
                    ReconstructedCell(
                        _evaluate(stencil, offset - 0.5),
                        _evaluate(stencil, offset + 0.5),
                        (_evaluate(stencil, offset - _GAUSS), _evaluate(stencil, offset + _GAUSS)),
                    )
                )
            except ValueError as error:
                msg = f'cell {index} quadratic reconstruction: {error}'
                raise ValueError(msg) from error
        return tuple(cells)

    def endpoint(
        self, end: VesselEnd, cells: tuple[ReconstructedCell, ...]
    ) -> tuple[ElasticFiniteVolume, VesselState]:
        """Extrapolate the nearest cell polynomial to the physical boundary."""
        if end is VesselEnd.INLET:
            return self.faces[0], cells[0].left
        return self.faces[-1], cells[-1].right

    def residual(
        self,
        cells: tuple[ReconstructedCell, ...],
        fluxes: BoundaryFluxes,
        friction: FluidFriction | None,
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
            if friction is not None:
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

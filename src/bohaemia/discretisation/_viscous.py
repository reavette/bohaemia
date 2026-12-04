"""High-order Kelvin-Voigt diffusion for finite-volume cell averages."""

from dataclasses import dataclass
from math import fsum, sqrt
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.discretisation._quadratic import QUADRATIC_MIN_CELLS, gauss_positions
from bohaemia.discretisation.finite_volume import ElasticFiniteVolume
from bohaemia.vessel import VesselState

if TYPE_CHECKING:
    from collections.abc import Sequence

    from bohaemia.discretisation.finite_volume import ElasticOperator

type _Stencil = tuple[tuple[int, float], ...]
type _Row = dict[int, float]
_CUBIC_CELLS = 4
_BOUNDARY_STENCIL_WIDTH = 1.5


def _weights(
    size: int, first: int, x: float, *, derivative: bool, ends: tuple[int, ...] = ()
) -> _Stencil:
    # Solve the transpose of the moment matrix in coordinates measured from x.
    columns = []
    count = size + len(ends)
    for i in range(first, first + size):
        left, right = i - x, i + 1 - x
        columns.append([(right**p - left**p) / p for p in range(1, count + 1)])
    columns.extend([0.0, *(p * (end - x) ** (p - 1) for p in range(1, count))] for end in ends)
    matrix = [
        [*row, float(i == int(derivative))] for i, row in enumerate(zip(*columns, strict=True))
    ]
    for i in range(count):
        pivot = max(range(i, count), key=lambda j: abs(matrix[j][i]))
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        divisor = matrix[i][i]
        matrix[i] = [term / divisor for term in matrix[i]]
        for j, row in enumerate(matrix):
            if j != i:
                multiplier = row[i]
                matrix[j] = [
                    old - multiplier * weight for old, weight in zip(row, matrix[i], strict=True)
                ]
    weights = [matrix[i][-1] for i in range(size)]
    # Constant data has exactly zero derivative, including at a boundary.
    if derivative:
        weights[0] = -fsum(weights[1:])
    return tuple(enumerate(weights, first))


def _product(stencil: _Stencil, values: Sequence[float]) -> float:
    return fsum(weight * values[index] for index, weight in stencil)


def _gradient(stencil: _Stencil, values: Sequence[float]) -> float:
    anchor = values[stencil[0][0]]
    return fsum(weight * (values[index] - anchor) for index, weight in stencil[1:])


@dataclass(frozen=True, slots=True)
class _Point:
    area: _Stencil
    area_gradient: _Stencil
    flow_gradient: _Stencil
    viscosity: float


class ViscousDiffusion:
    """Implicit diffusion with a shared face flux and a variable area multiplier."""

    def __init__(self, operator: ElasticOperator) -> None:
        self.operator = operator
        self.width = operator.grid.cell_width
        self.count = operator.grid.cell_count
        left = self._gamma(0)
        right = self._gamma(self.count)
        self.ends = tuple(end for end, gamma in ((0, left), (self.count, right)) if gamma)
        self.faces = tuple(self._point(i) for i in range(self.count + 1))
        self.quadrature = tuple(
            tuple(self._point(x) for x in gauss_positions(i + 0.5, 1.0)) for i in range(self.count)
        )

    @staticmethod
    def enabled(operator: ElasticOperator) -> bool:
        """Check whether the vessel has a nonzero sampled wall viscosity."""
        if isinstance(operator, ElasticFiniteVolume):
            return bool(operator.wall.gamma)
        return (
            any(wall.gamma for wall in operator.cell_walls)
            or any(
                operator.face_operator(i).wall.gamma for i in range(operator.grid.cell_count + 1)
            )
            or any(
                operator.wall_at(position).gamma
                for centre in operator.grid.cell_centres
                for position in gauss_positions(centre, operator.grid.cell_width)
            )
        )

    def _gamma(self, x: float) -> float:
        if isinstance(self.operator, ElasticFiniteVolume):
            return self.operator.wall.gamma
        position = self.operator.grid.length if x == self.count else x * self.width
        return self.operator.wall_at(position).gamma

    def _point(self, x: float, *, face_flux: bool = True) -> _Point:
        count = min(_CUBIC_CELLS, self.count)
        first = min(max(int(x) - 2, 0), self.count - count)
        ends = tuple(
            end
            for end in self.ends
            if abs(x - end) <= _BOUNDARY_STENCIL_WIDTH or self.count == QUADRATIC_MIN_CELLS
        )
        viscosity = self._gamma(x) / self.operator.density
        if face_flux and x in (0, self.count):
            viscosity = 0.0
        return _Point(
            _weights(count, first, x, derivative=False),
            _weights(count, first, x, derivative=True),
            _weights(count, first, x, derivative=True, ends=ends),
            viscosity,
        )

    def pressure(self, states: tuple[VesselState, ...], position: float) -> float:
        """Evaluate viscous pressure at a physical position on this stage state."""
        x = position / self.width
        if position in (0, self.operator.grid.length):
            return 0.0
        point = self._point(x, face_flux=False)
        areas = [state.area for state in states]
        flows = [state.flow for state in states]
        return (
            -self._gamma(x)
            * _gradient(point.flow_gradient, flows)
            / (self.width * sqrt(_product(point.area, areas)))
        )

    def _rows(self, areas: Sequence[float]) -> list[_Row]:
        # Integrate A G_x by parts, with G = gamma Q_x / (rho sqrt(A)).
        faces = [
            (point, point.viscosity * sqrt(_product(point.area, areas))) for point in self.faces
        ]
        rows = []
        for i, points in enumerate(self.quadrature):
            row: _Row = {}
            lo, left = faces[i]
            hi, right = faces[i + 1]
            for point, scale in ((lo, -left), (hi, right)):
                _add(row, point.flow_gradient, scale)
            for point in points:
                area = _product(point.area, areas)
                factor = -point.viscosity * _gradient(point.area_gradient, areas) / (2 * sqrt(area))
                _add(row, point.flow_gradient, factor)
            rows.append({j: weight / self.width**2 for j, weight in row.items()})
        return rows

    def stage(
        self, states: tuple[VesselState, ...], diagonal: float
    ) -> tuple[tuple[VesselState, ...], tuple[float, ...]]:
        """Solve the flow stage at fixed area and return its diffusion rates."""
        rows = self._rows([state.area for state in states])
        flows = [state.flow for state in states]
        if diagonal:
            updated = _solve(rows, flows, diagonal)
            stage = tuple(
                VesselState(state.area, flow) for state, flow in zip(states, updated, strict=True)
            )
            return stage, tuple(
                (new - old) / diagonal for new, old in zip(updated, flows, strict=True)
            )
        rates = tuple(
            fsum(weight * (flows[j] - flows[i]) for j, weight in row.items())
            for i, row in enumerate(rows)
        )
        return states, rates


def _add(row: _Row, stencil: _Stencil, scale: float) -> None:
    for index, weight in stencil:
        row[index] = row.get(index, 0.0) + scale * weight


def _solve(rows: list[_Row], flows: list[float], diagonal: float) -> list[float]:
    matrix = [
        {j: -diagonal * weight for j, weight in row.items() if i != j} for i, row in enumerate(rows)
    ]
    bandwidth = max(abs(i - j) for i, row in enumerate(matrix) for j in row)
    rhs = flows.copy()
    # Track each row sum separately during elimination. In the stiff limit
    # adding the identity to the diffusion diagonal would lose the constant mode.
    sums = [1.0] * len(matrix)
    pivots = []
    for i, row in enumerate(matrix):
        pivot = sums[i] - fsum(row.values())
        require_finite(diffusion_pivot=pivot, positive=True)
        pivots.append(pivot)
        for j in range(i + 1, min(i + bandwidth + 1, len(matrix))):
            lower = matrix[j]
            weight = lower.pop(i, 0.0) / pivot
            if weight:
                rhs[j] -= weight * rhs[i]
                sums[j] -= weight * sums[i]
                for k, upper in row.items():
                    if k != j:
                        lower[k] = lower.get(k, 0.0) - weight * upper
    for i in range(len(matrix) - 1, -1, -1):
        row = matrix[i]
        rhs[i] = (rhs[i] - fsum(weight * rhs[j] for j, weight in row.items())) / pivots[i]
    return rhs

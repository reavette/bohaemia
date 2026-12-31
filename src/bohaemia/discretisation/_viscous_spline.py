"""Local-support spline basis and banded solves for wall diffusion."""

from bisect import bisect_right
from math import fsum
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite

if TYPE_CHECKING:
    from collections.abc import Sequence

# Coordinates are in cell widths. All interior knots lie on cell faces.
_GAUSS = (
    (0.0198550717512319, 0.0506142681451882),
    (0.101666761293187, 0.1111905172266873),
    (0.2372337950418355, 0.1568533229389435),
    (0.4082826787521751, 0.181341891689181),
    (0.5917173212478249, 0.181341891689181),
    (0.7627662049581645, 0.1568533229389435),
    (0.898333238706813, 0.1111905172266873),
    (0.9801449282487681, 0.0506142681451882),
)
type Band = list[dict[int, float]]


class BandFactor(NamedTuple):
    """Banded elimination with separately tracked row sums."""

    lower: Band
    upper: Band
    pivots: list[float]

    @classmethod
    def factor(cls, rows: Band, sums: Sequence[float], bandwidth: int) -> BandFactor:
        """Factor a band matrix specified by off-diagonals and row sums."""
        rows = [row.copy() for row in rows]
        sums = list(sums)
        lower: Band = [{} for _ in rows]
        pivots = []
        for i, row in enumerate(rows):
            pivot = sums[i] - fsum(row.values())
            require_finite(diffusion_pivot=pivot, positive=True)
            pivots.append(pivot)
            for j in range(i + 1, min(i + bandwidth + 1, len(rows))):
                target = rows[j]
                multiplier = target.pop(i, 0.0) / pivot
                if multiplier:
                    lower[j][i] = multiplier
                    sums[j] -= multiplier * sums[i]
                    for k, value in row.items():
                        if k != j:
                            target[k] = target.get(k, 0.0) - multiplier * value
        return cls(lower, rows, pivots)

    def solve(self, rhs: Sequence[float]) -> list[float]:
        """Solve for a new right-hand side using the stored factorisation."""
        values = list(rhs)
        for i, row in enumerate(self.lower):
            values[i] -= fsum(value * values[j] for j, value in row.items())
        for i in range(len(values) - 1, -1, -1):
            values[i] = (
                values[i] - fsum(value * values[j] for j, value in self.upper[i].items())
            ) / self.pivots[i]
        return values


class Shape(NamedTuple):
    """Values and derivatives of the active basis functions at one position."""

    first: int
    values: tuple[float, ...]
    gradients: tuple[float, ...]

    def value(self, coefficients: Sequence[float]) -> float:
        """Evaluate the spline in cell coordinates."""
        return fsum(v * coefficients[i] for i, v in enumerate(self.values, self.first))

    def gradient(self, coefficients: Sequence[float]) -> float:
        """Evaluate the derivative in cell coordinates."""
        anchor = coefficients[self.first]
        return fsum(
            v * (coefficients[i] - anchor) for i, v in enumerate(self.gradients, self.first)
        )


class QuadraturePoint(NamedTuple):
    """Coordinate, weight, and cached basis on one cell."""

    position: float
    weight: float
    shape: Shape


class CellAverageSpline:
    """Open spline with one coefficient per finite-volume cell."""

    def __init__(self, count: int) -> None:
        self.count = count
        self.degree = min(4, count - 1)
        self.knots = (
            (0,) * (self.degree + 1) + tuple(range(3, count - 2)) + (count,) * (self.degree + 1)
        )
        self.points = tuple(
            tuple(QuadraturePoint(i + x, w, self.shape(i + x)) for x, w in _GAUSS)
            for i in range(count)
        )
        self.averages = []
        for points in self.points:
            row: dict[int, float] = {}
            for _, weight, shape in points:
                for j, value in enumerate(shape.values, shape.first):
                    row[j] = row.get(j, 0.0) + weight * value
            self.averages.append(row)
        off_diagonals = [
            {j: weight for j, weight in row.items() if i != j}
            for i, row in enumerate(self.averages)
        ]
        self.transform = BandFactor.factor(off_diagonals, [1.0] * count, self.degree)

    def shape(self, x: float) -> Shape:
        """Evaluate the active B-splines by the Cox-de Boor recurrence."""
        knots, degree = self.knots, self.degree
        span = min(bisect_right(knots, x) - 1, self.count - 1)
        first = span - degree
        values = [0.0] * degree + [1.0]
        gradients = [0.0] * (degree + 1)
        for order in range(1, degree + 1):
            updated = [0.0] * (degree + 1)
            for offset in range(degree - order, degree + 1):
                i = first + offset
                left = knots[i + order] - knots[i]
                right = knots[i + order + 1] - knots[i + 1]
                a = values[offset] / left if left else 0.0
                b = values[offset + 1] / right if right and offset < degree else 0.0
                updated[offset] = (x - knots[i]) * a + (knots[i + order + 1] - x) * b
                gradients[offset] = order * (a - b)
            values = updated
        return Shape(first, tuple(values), tuple(gradients))

    def cell_means(self, coefficients: Sequence[float]) -> tuple[float, ...]:
        """Map the spline back to finite-volume averages."""
        return tuple(
            fsum(value * coefficients[j] for j, value in row.items()) for row in self.averages
        )

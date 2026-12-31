"""Energy-dissipating high-order Kelvin-Voigt diffusion."""

from math import fsum, sqrt
from typing import TYPE_CHECKING

from bohaemia.discretisation._viscous_spline import (
    _GAUSS,
    Band,
    BandFactor,
    CellAverageSpline,
)
from bohaemia.discretisation.finite_volume import ElasticFiniteVolume
from bohaemia.vessel import VesselState

if TYPE_CHECKING:
    from collections.abc import Sequence

    from bohaemia.discretisation.finite_volume import ElasticOperator

type _Stencil = tuple[tuple[int, float], ...]


def _weights(size: int, first: int, x: float) -> _Stencil:
    # Solve the transpose of the moment matrix in coordinates measured from x.
    columns = []
    for i in range(first, first + size):
        left, right = i - x, i + 1 - x
        columns.append([(right**p - left**p) / p for p in range(1, size + 1)])
    matrix = [[*row, float(i == 0)] for i, row in enumerate(zip(*columns, strict=True))]
    for i in range(size):
        pivot = max(range(i, size), key=lambda j: abs(matrix[j][i]))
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
    return tuple(enumerate(weights, first))


def _product(stencil: _Stencil, values: Sequence[float]) -> float:
    return fsum(weight * values[index] for index, weight in stencil)


class ViscousDiffusion:
    """Weak diffusion in a continuous spline, advanced as cell averages."""

    def __init__(self, operator: ElasticOperator) -> None:
        self.operator = operator
        self.width = operator.grid.cell_width
        self.count = operator.grid.cell_count
        self.spline = CellAverageSpline(self.count)
        self.area_points = tuple(
            tuple(self._area_weights(i, point.position) for point in points)
            for i, points in enumerate(self.spline.points)
        )
        self.viscosities = tuple(
            tuple(
                self._gamma(point.position) / (operator.density * self.width**2) for point in points
            )
            for points in self.spline.points
        )

    @staticmethod
    def enabled(operator: ElasticOperator) -> bool:
        """Check wall viscosity at the same abscissae used for assembly."""
        if isinstance(operator, ElasticFiniteVolume):
            return bool(operator.wall.gamma)
        width = operator.grid.cell_width
        return any(
            operator.wall_at((i + x) * width).gamma
            for i in range(operator.grid.cell_count)
            for x, _ in _GAUSS
        )

    def _gamma(self, x: float) -> float:
        if isinstance(self.operator, ElasticFiniteVolume):
            return self.operator.wall.gamma
        return self.operator.wall_at(x * self.width).gamma

    def _area_weights(self, cell: int, x: float) -> _Stencil:
        count = min(4, self.count)
        return _weights(count, min(max(cell - 2, 0), self.count - count), x)

    @staticmethod
    def area_at(areas: Sequence[float], cell: int, weights: _Stencil) -> float:
        """Use the cell mean where its area reconstruction loses positivity."""
        value = _product(weights, areas)
        return value if value > 0 else areas[cell]

    def pressure(self, states: tuple[VesselState, ...], position: float) -> float:
        """Evaluate the viscous pressure from the stage spline at a probe."""
        if position in (0, self.operator.grid.length):
            return 0.0
        x = position / self.width
        cell = min(int(x), self.count - 1)
        areas = [state.area for state in states]
        area = self.area_at(areas, cell, self._area_weights(cell, x))
        coefficients = self.spline.transform.solve(
            [state.flow - states[0].flow for state in states]
        )
        return (
            -self._gamma(x)
            * self.spline.shape(x).gradient(coefficients)
            / (self.width * sqrt(area))
        )

    def _matrices(self, areas: Sequence[float]) -> tuple[Band, Band, list[float]]:
        # The common physical factor rho * width cancels between mass and stiffness.
        mass: Band = [{} for _ in areas]
        stiffness: Band = [{} for _ in areas]
        mass_sums = [0.0] * self.count
        for cell, points in enumerate(self.spline.points):
            for point, weights, viscosity in zip(
                points, self.area_points[cell], self.viscosities[cell], strict=True
            ):
                area = self.area_at(areas, cell, weights)
                mass_weight = point.weight / area
                stiffness_weight = point.weight * viscosity / sqrt(area)
                shape = point.shape
                for a, (value, gradient) in enumerate(
                    zip(shape.values, shape.gradients, strict=True)
                ):
                    i = shape.first + a
                    mass_sums[i] += mass_weight * value
                    # Store only off-diagonals. The stiffness row sum is exactly zero.
                    for b in range(a):
                        j = shape.first + b
                        m = mass[i].get(j, 0.0) + mass_weight * value * shape.values[b]
                        k = (
                            stiffness[i].get(j, 0.0)
                            + stiffness_weight * gradient * shape.gradients[b]
                        )
                        mass[i][j] = mass[j][i] = m
                        stiffness[i][j] = stiffness[j][i] = k
        return mass, stiffness, mass_sums

    def stage(
        self, states: tuple[VesselState, ...], diagonal: float
    ) -> tuple[tuple[VesselState, ...], tuple[float, ...]]:
        """Solve (M + diagonal K) for the stage rate at fixed area."""
        perturbations = [state.flow - states[0].flow for state in states]
        if not any(perturbations):
            return states, (0.0,) * self.count
        q = self.spline.transform.solve(perturbations)
        mass, stiffness, sums = self._matrices([state.area for state in states])
        rhs = [
            -fsum(weight * (q[j] - q[i]) for j, weight in row.items())
            for i, row in enumerate(stiffness)
        ]
        factor = BandFactor.factor(
            [
                {j: weight + diagonal * stiff[j] for j, weight in row.items()}
                for row, stiff in zip(mass, stiffness, strict=True)
            ],
            sums,
            self.spline.degree,
        )
        rates = self.spline.cell_means(factor.solve(rhs))
        if not diagonal:
            return states, rates
        return tuple(
            VesselState(state.area, state.flow + diagonal * rate)
            for state, rate in zip(states, rates, strict=True)
        ), rates

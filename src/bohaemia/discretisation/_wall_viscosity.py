"""Implicit Kelvin-Voigt flow diffusion within a vessel."""

from itertools import pairwise, repeat
from math import sqrt
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.discretisation.finite_volume import ElasticFiniteVolume
from bohaemia.vessel import VesselState

if TYPE_CHECKING:
    from bohaemia.discretisation.finite_volume import ElasticOperator


def _face_coefficient(left: float, right: float) -> float:
    """Combine the diffusion resistances of the two half cells."""
    low, high = sorted((left, right))
    return 2 / (1 + low / high) * low if high else 0.0


def advance_wall_viscosity(
    operator: ElasticOperator, states: tuple[VesselState, ...], timestep: float
) -> tuple[VesselState, ...]:
    """Diffuse flow at fixed area, with zero viscous pressure at each vessel end."""
    if len(states) == 1:
        return states
    if isinstance(operator, ElasticFiniteVolume):
        if not operator.wall.gamma:
            return states
        gammas = repeat(operator.wall.gamma, len(states))
    else:
        coefficients = tuple(wall.gamma for wall in operator.cell_walls)
        if not any(coefficients):
            return states
        gammas = iter(coefficients)

    cell_coefficients = [
        gamma / sqrt(state.area) for gamma, state in zip(gammas, states, strict=True)
    ]
    faces = [0.0, *(_face_coefficient(a, b) for a, b in pairwise(cell_coefficients)), 0.0]
    width = operator.grid.cell_width
    scale = timestep / width / width / operator.density

    # Eliminate from left to right. Keep the diagonal surplus separate to avoid
    # subtracting diffusion coefficients when the implicit step is stiff.
    reduced = []
    previous_weight = 1.0
    previous_flow = 0.0
    for state, (left, right) in zip(states, pairwise(faces), strict=True):
        left_coupling = scale * state.area * left * previous_weight
        right_coupling = scale * state.area * right
        surplus = 1 + left_coupling
        diagonal = surplus + right_coupling
        require_finite(viscous_diagonal=diagonal)
        previous_flow = state.flow / surplus + left_coupling / surplus * previous_flow
        previous_weight = surplus / diagonal
        reduced.append((previous_flow * previous_weight, right_coupling / diagonal))

    updated = []
    flow = 0.0
    for state, (offset, weight) in zip(reversed(states), reversed(reduced), strict=True):
        flow = offset + weight * flow
        updated.append(VesselState(state.area, flow))
    updated.reverse()
    return tuple(updated)

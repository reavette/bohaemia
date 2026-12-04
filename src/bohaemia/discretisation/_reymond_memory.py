"""Cell-averaged Holenstein modes and their third-order spatial reconstruction."""

from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

from bohaemia.discretisation._quadratic import (
    QuadraticFiniteVolume,
    gauss_positions,
    quadratic_value,
)
from bohaemia.discretisation.finite_volume import ElasticFiniteVolume, TaperedElasticFiniteVolume
from bohaemia.vessel.reymond import HolensteinHistory
from bohaemia.vessel.wall import ReymondElasticWallLaw

if TYPE_CHECKING:
    from collections.abc import Callable

    from bohaemia.discretisation.finite_volume import ElasticOperator
    from bohaemia.vessel.reymond import ReymondWall
    from bohaemia.vessel.state import VesselState
    from bohaemia.vessel.wall import WallLaw

type History = tuple[HolensteinHistory, ...]
type HistoryRates = tuple[tuple[float, ...], ...]


def _material(wall: WallLaw) -> ReymondWall:
    if not isinstance(wall, ReymondElasticWallLaw):
        msg = 'Holenstein memory requires a Reymond wall throughout the vessel'
        raise TypeError(msg)
    return wall.material


@dataclass(frozen=True, slots=True)
class ReymondMemory:
    """Resolve wall memory for a single vessel on its existing finite-volume grid."""

    operator: ElasticOperator
    materials: tuple[ReymondWall, ...]

    @classmethod
    def for_vessel(cls, operator: ElasticOperator) -> ReymondMemory | None:
        """Return a memory operator when the vessel uses a nonzero creep coefficient."""
        if isinstance(operator, ElasticFiniteVolume):
            wall = operator.wall
            if isinstance(wall, ReymondElasticWallLaw) and wall.material.creep_coefficient:
                return cls(operator, (wall.material,) * operator.grid.cell_count)
            return None
        if not any(
            isinstance(wall, ReymondElasticWallLaw) and wall.material.creep_coefficient
            for wall in operator.cell_walls
        ):
            return None
        materials = []
        width = operator.grid.cell_width
        for centre, wall in zip(operator.grid.cell_centres, operator.cell_walls, strict=True):
            left, right = gauss_positions(centre, width)
            reference = (
                _material(operator.wall_at(left)).reference_area
                + _material(operator.wall_at(right)).reference_area
            ) / 2
            materials.append(replace(_material(wall), reference_area=reference))
        return cls(operator, tuple(materials))

    def initial_history(self) -> History:
        """Set historical loading to the equilibrium reference area in each cell."""
        return tuple(HolensteinHistory.equilibrium(wall.reference_area) for wall in self.materials)

    def stage(
        self, states: tuple[VesselState, ...], predictor: History, diagonal: float
    ) -> tuple[History, HistoryRates]:
        """Resolve the local implicit modes with conservative area held fixed."""
        results = [
            wall.history_stage(state.area, history, diagonal)
            for wall, state, history in zip(self.materials, states, predictor, strict=True)
        ]
        history, rates = zip(*results, strict=True)
        return history, rates

    def walls(
        self, history: History, distensibility_factor: float = 1.0
    ) -> Callable[[float], WallLaw]:
        """Recover the common instantaneous wall at faces, Gauss points and probes."""
        operator = self.operator
        width = operator.grid.cell_width
        offsets = tuple(
            wall.creep_area(state) for wall, state in zip(self.materials, history, strict=True)
        )

        def wall_at(position: float) -> WallLaw:
            wall = (
                operator.wall
                if isinstance(operator, ElasticFiniteVolume)
                else operator.wall_at(position)
            )
            if not isinstance(wall, ReymondElasticWallLaw):
                msg = 'wall memory can only be applied to a Reymond wall'
                raise TypeError(msg)
            index = min(max(int(position / width), 1), len(offsets) - 2)
            offset = position / width - index - 0.5
            creep = quadratic_value(offsets[index - 1], offsets[index], offsets[index + 1], offset)
            material = wall.material
            if distensibility_factor != 1.0:
                material = replace(
                    material,
                    reference_distensibility=material.reference_distensibility
                    * distensibility_factor,
                )
            return replace(wall, material=material, creep_area=creep)

        return wall_at

    def reconstruction(
        self,
        history: History,
        momentum_correction: tuple[float, ...] | None = None,
        distensibility_factor: float = 1.0,
    ) -> QuadraticFiniteVolume:
        """Use the frozen stage geometry in the existing well-balanced operator."""
        return QuadraticFiniteVolume(
            TaperedElasticFiniteVolume(
                self.operator.grid, self.walls(history, distensibility_factor)
            ),
            momentum_correction,
        )

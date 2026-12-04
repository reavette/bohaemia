"""CFL-controlled integration of an elastic vessel with optional fluid friction."""

from dataclasses import dataclass, field
from itertools import pairwise
from typing import TYPE_CHECKING

from bohaemia.discretisation._quadratic import THIRD_ORDER, QuadraticFiniteVolume
from bohaemia.discretisation._runge_kutta import ARK3, SSPRK3, ExplicitStepLimitError, accept_step
from bohaemia.discretisation._runge_kutta import step as runge_kutta_step
from bohaemia.discretisation._stepping import (
    advance_cells,
    maximum_signal_speed,
    next_time,
    predict_cells,
    require_cfl,
    require_time_interval,
)
from bohaemia.discretisation._viscous import ViscousDiffusion
from bohaemia.discretisation.finite_volume import ConservedPair

if TYPE_CHECKING:
    from collections.abc import Callable, Iterator, Sequence
    from typing import Literal

    from bohaemia.discretisation.finite_volume import BoundaryFluxes, ElasticOperator
    from bohaemia.vessel import FluidFriction, VesselState


@dataclass(frozen=True, slots=True)
class VesselSnapshot:
    """Cell states at a time in seconds, ordered from inlet to outlet."""

    time: float
    states: tuple[VesselState, ...]
    face_states: tuple[VesselState, VesselState] | None = None


@dataclass(frozen=True, slots=True)
class ElasticVesselSolver:
    """Advance an elastic finite-volume operator with an explicit CFL limit."""

    operator: ElasticOperator
    cfl: float = 0.5
    friction: FluidFriction | None = None
    accuracy_order: Literal[1, 3] = THIRD_ORDER
    _quadratic: QuadraticFiniteVolume | None = field(init=False, repr=False, compare=False)
    _diffusion: ViscousDiffusion | None = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        """Require a CFL number in the interval (0, 1]."""
        require_cfl(self.cfl)
        if type(self.accuracy_order) is not int or self.accuracy_order not in (1, THIRD_ORDER):
            msg = 'accuracy_order must be 1 or 3'
            raise ValueError(msg)
        quadratic = (
            QuadraticFiniteVolume(self.operator) if self.accuracy_order == THIRD_ORDER else None
        )
        diffusion = None
        if quadratic is not None and ViscousDiffusion.enabled(self.operator):
            diffusion = ViscousDiffusion(self.operator)
        object.__setattr__(self, '_quadratic', quadratic)
        object.__setattr__(self, '_diffusion', diffusion)

    def solve(
        self,
        initial_states: Sequence[VesselState],
        *,
        end_time: float,
        boundary_fluxes: Callable[[VesselSnapshot], BoundaryFluxes],
        start_time: float = 0.0,
        time_stops: Sequence[float] = (),
    ) -> Iterator[VesselSnapshot]:
        """Yield the initial state and each accepted step through the requested end time.

        The boundary callback returns fluxes for the snapshot at the start of each step.
        When enabled, friction damps the flow after the flux update, at the updated area.
        """
        require_time_interval(start_time, end_time)

        states = tuple(initial_states)
        if len(states) != self.operator.grid.cell_count:
            msg = 'initial_states must contain one entry per grid cell'
            raise ValueError(msg)

        snapshot = VesselSnapshot(start_time, states)
        limit = self._timestep_limit(snapshot)
        if self._quadratic is not None and start_time < end_time:
            limit = min(limit, self._reconstructed_timestep_limit(snapshot, self._quadratic))
        yield snapshot

        stops = (start_time, *time_stops, end_time)
        if time_stops and not all(before < after for before, after in pairwise(stops)):
            msg = 'time_stops must be strictly increasing inside the simulation interval'
            raise ValueError(msg)
        for target in stops[1:]:
            while snapshot.time < target:
                step_time = next_time(snapshot.time, target, limit)
                if self._quadratic is not None:
                    snapshot, limit = self._try_third(
                        snapshot, step_time, boundary_fluxes, self._quadratic
                    )
                else:
                    states = advance_cells(
                        self.operator,
                        snapshot.states,
                        boundary_fluxes(snapshot),
                        time_interval=(snapshot.time, step_time),
                        friction=self.friction,
                    )
                    snapshot = VesselSnapshot(step_time, states)
                    limit = self._timestep_limit(snapshot)
                yield snapshot

    def _timestep_limit(self, snapshot: VesselSnapshot) -> float:
        speed = maximum_signal_speed(self.operator, snapshot.states, snapshot.time)
        return self.cfl * self.operator.grid.cell_width / speed

    def _reconstructed_timestep_limit(
        self, snapshot: VesselSnapshot, operator: QuadraticFiniteVolume
    ) -> float:
        return operator.explicit_timestep_limit(
            operator.reconstruct(snapshot.states), self.friction, cfl=self.cfl
        )

    def _try_third(
        self,
        before: VesselSnapshot,
        end: float,
        boundary: Callable[[VesselSnapshot], BoundaryFluxes],
        operator: QuadraticFiniteVolume,
    ) -> tuple[VesselSnapshot, float]:
        return accept_step(
            before.time,
            end,
            lambda time: self._advance_third(before, time, boundary, operator),
            lambda _: (),
        )

    def _advance_third(
        self,
        before: VesselSnapshot,
        end: float,
        boundary: Callable[[VesselSnapshot], BoundaryFluxes],
        operator: QuadraticFiniteVolume,
    ) -> tuple[VesselSnapshot, float]:
        def predict(
            time: float, rates: Sequence[tuple[float, tuple[ConservedPair, ...]]]
        ) -> VesselSnapshot:
            return VesselSnapshot(
                time, predict_cells(before.states, [item for item in rates if item[1]])
            )

        def evaluate(
            stage: VesselSnapshot, diagonal: float
        ) -> tuple[tuple[ConservedPair, ...], tuple[ConservedPair, ...], None]:
            states = stage.states
            stiff = ()
            if self._diffusion is not None:
                states, rates = self._diffusion.stage(states, diagonal)
                stiff = tuple(ConservedPair(0, rate) for rate in rates)
            cells = operator.reconstruct(states)
            limit = operator.explicit_timestep_limit(cells, self.friction, cfl=self.cfl)
            if end - before.time > limit:
                raise ExplicitStepLimitError(limit)
            at_stage = VesselSnapshot(stage.time, states, (cells[0].left, cells[-1].right))
            return operator.residual(cells, boundary(at_stage), self.friction), stiff, None

        after, _ = runge_kutta_step(
            ARK3 if self._diffusion is not None else SSPRK3,
            (before.time, end),
            predict,
            evaluate,
        )
        limit = min(
            self._timestep_limit(after), self._reconstructed_timestep_limit(after, operator)
        )
        return after, limit

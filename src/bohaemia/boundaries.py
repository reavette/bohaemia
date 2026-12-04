"""Characteristic boundary conditions for a uniform elastic vessel."""

from dataclasses import dataclass
from math import inf, isfinite
from typing import TYPE_CHECKING

from bohaemia._validation import require_finite
from bohaemia.characteristics import VesselEnd
from bohaemia.solver import BoundaryFluxes
from bohaemia.state import VesselState

if TYPE_CHECKING:
    from collections.abc import Callable

    from bohaemia.finite_volume import ElasticOperator
    from bohaemia.solver import VesselSnapshot
    from bohaemia.wall import ExponentialWaveSpeedWallLaw

_BISECTION_STEPS = 80
_SUBCRITICAL_SHIFT_LIMIT = 6.0


def _bisect_boundary_residual(
    interior: VesselState,
    initial_residual: float,
    sample: Callable[[float], tuple[VesselState, float] | None],
) -> VesselState | None:
    """Find a zero of the increasing residual on the admissible branch."""
    direction = -1 if initial_residual > 0 else 1
    # At |x| = 6 with positive sqrt(kappa), the midpoint has |u| > 2*speed
    # and c < 2*speed. The connected subcritical branch must end before |x| = 6.
    lower, upper = 0.0, _SUBCRITICAL_SHIFT_LIMIT
    best_state, best_error = interior, abs(initial_residual)
    bracketed = False
    for _ in range(_BISECTION_STEPS):
        middle = (lower + upper) / 2
        if middle in (lower, upper):
            break
        candidate = sample(direction * middle)
        if candidate is None:
            upper = middle
            continue
        state, value = candidate
        if value == 0:
            return state
        if abs(value) < best_error:
            best_state, best_error = state, abs(value)
        if value * direction > 0:
            upper = middle
            bracketed = True
        else:
            lower = middle
    return best_state if bracketed else None


def _subcritical_speed(
    wall: ExponentialWaveSpeedWallLaw, interior: VesselState, end: VesselEnd
) -> float:
    speed = wall.wave_speed(interior.area)
    require_finite(wave_speed=speed, positive=True)
    if not abs(interior.velocity) < speed:
        msg = f'{end.value} boundary requires a subcritical interior state'
        raise ValueError(msg)
    return speed


def _branch_states(
    wall: ExponentialWaveSpeedWallLaw, interior: VesselState, end: VesselEnd, speed: float
) -> Callable[[float], VesselState | None]:
    # At fixed outgoing invariant, an increment x in Phi/speed changes u/speed by +/- x.
    velocity = interior.velocity
    mach = velocity / speed
    velocity_sign = 1 if end is VesselEnd.INLET else -1
    integral = wall.characteristic_integral(interior.area)
    sqrt_kappa = wall.reference_wave_speed / speed
    kappa_scale = (wall.alpha / 2 / sqrt_kappa) / sqrt_kappa
    require_finite(kappa_scale=kappa_scale)
    turning_point = (1 / kappa_scale - velocity_sign * mach) / 2 if kappa_scale else inf

    def mach_on_branch(shift: float) -> float:
        return (mach + velocity_sign * shift) * (1 - kappa_scale * shift)

    def state_at_shift(shift: float) -> VesselState | None:
        if shift == 0:
            return interior
        if 1 - kappa_scale * shift <= 0 or not abs(mach_on_branch(shift)) < 1:
            return None
        # The Mach number is quadratic in x. Its turning point can separate two subcritical regions.
        if (
            min(0, shift) < turning_point < max(0, shift)
            and abs(mach_on_branch(turning_point)) >= 1
        ):
            return None
        try:
            area = wall.area_from_characteristic_integral(integral + speed * shift)
            return VesselState(area, area * (velocity + velocity_sign * speed * shift))
        except ValueError:
            return None

    return state_at_shift


def _boundary_state(
    wall: ExponentialWaveSpeedWallLaw,
    interior: VesselState,
    end: VesselEnd,
    residual: Callable[[VesselState], float],
) -> VesselState:
    speed = _subcritical_speed(wall, interior, end)
    initial_residual = residual(interior)
    require_finite(boundary_residual=initial_residual)
    if initial_residual == 0:
        return interior
    state_at_shift = _branch_states(wall, interior, end, speed)

    def sample(shift: float) -> tuple[VesselState, float] | None:
        state = state_at_shift(shift)
        if state is None:
            return None
        try:
            value = residual(state)
        except ValueError:
            return None
        if not isfinite(value):
            return None
        return state, value

    # On this branch the inlet residual derivative is u+c, and the outlet
    # residual derivative is dP/dA - impedance*(u-c). Both are positive.
    state = _bisect_boundary_residual(interior, initial_residual, sample)
    if state is None or not abs(state.velocity) < wall.wave_speed(state.area):
        msg = f'{end.value} condition has no solution on the connected subcritical branch'
        raise ValueError(msg)
    return state


def prescribed_inlet_state(
    wall: ExponentialWaveSpeedWallLaw, interior: VesselState, *, flow: float
) -> VesselState:
    """Solve the inlet state at the prescribed downstream flow in m³/s and fixed W-."""
    require_finite(inlet_flow=flow)
    return _boundary_state(wall, interior, VesselEnd.INLET, lambda state: state.flow - flow)


@dataclass(frozen=True, slots=True)
class TerminalImpedance:
    """Outlet law P - reference_pressure = impedance * (Q - reference_flow).

    Use Pa, m³/s and Pa·s/m³. A resistance to a fixed distal pressure uses reference_flow=0.
    """

    impedance: float
    reference_pressure: float
    reference_flow: float = 0.0

    def __post_init__(self) -> None:
        """Validate the reference and require non-negative impedance."""
        require_finite(
            impedance=self.impedance,
            reference_pressure=self.reference_pressure,
            reference_flow=self.reference_flow,
        )
        if self.impedance < 0:
            msg = 'impedance must be non-negative'
            raise ValueError(msg)

    @classmethod
    def matched(cls, wall: ExponentialWaveSpeedWallLaw) -> TerminalImpedance:
        """Match the linear forward-wave impedance at the wall reference state at rest."""
        impedance = wall.density * wall.reference_wave_speed / wall.reference_area
        return cls(impedance, wall.reference_pressure)

    def state(self, wall: ExponentialWaveSpeedWallLaw, interior: VesselState) -> VesselState:
        """Solve the outlet state at the specified impedance and fixed W+."""

        def residual(state: VesselState) -> float:
            pressure_change = wall.pressure(state.area) - self.reference_pressure
            return pressure_change - self.impedance * (state.flow - self.reference_flow)

        return _boundary_state(wall, interior, VesselEnd.OUTLET, residual)


@dataclass(frozen=True, slots=True)
class CharacteristicBoundaries:
    """Boundary callback coupling a prescribed inflow and a terminal impedance."""

    operator: ElasticOperator
    inlet_flow: Callable[[float], float]
    outlet: TerminalImpedance

    def __call__(self, snapshot: VesselSnapshot) -> BoundaryFluxes:
        """Return physical fluxes evaluated at the reconstructed vessel ends."""
        inlet_operator, inlet_interior = self.operator.endpoint(VesselEnd.INLET, snapshot.states[0])
        outlet_operator, outlet_interior = self.operator.endpoint(
            VesselEnd.OUTLET, snapshot.states[-1]
        )
        inlet = prescribed_inlet_state(
            inlet_operator.wall, inlet_interior, flow=self.inlet_flow(snapshot.time)
        )
        outlet = self.outlet.state(outlet_operator.wall, outlet_interior)
        return BoundaryFluxes(
            inlet_operator.physical_flux(inlet), outlet_operator.physical_flux(outlet)
        )

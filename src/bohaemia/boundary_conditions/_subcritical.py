"""Connected subcritical characteristic branches for vessel-end conditions."""

from math import inf, isfinite
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.vessel import ExponentialWaveSpeedWallLaw, SquareRootWallLaw, VesselEnd, VesselState
from bohaemia.vessel.wall import ReymondElasticWallLaw

if TYPE_CHECKING:
    from collections.abc import Callable

    from bohaemia.vessel import WallLaw

_BISECTION_STEPS = 80
_NEWTON_STEPS = 8
_BRANCH_SUBDIVISIONS = 16
SUBCRITICAL_SHIFT_LIMIT = 6.0


def _bisect_boundary_residual(
    interior: VesselState,
    initial_residual: float,
    sample: Callable[[float], tuple[VesselState, float] | None],
) -> VesselState | None:
    """Find a zero of the increasing residual on the admissible branch."""
    direction = -1 if initial_residual > 0 else 1
    # Both wall laws reach a sonic point or the edge of their domain before |x| = 6.
    lower, upper = 0.0, SUBCRITICAL_SHIFT_LIMIT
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


def subcritical_speed(wall: WallLaw, interior: VesselState, end: VesselEnd) -> float:
    speed = wall.wave_speed(interior.area)
    require_finite(wave_speed=speed, positive=True)
    if not abs(interior.velocity) < speed:
        msg = f'{end.value} boundary requires a subcritical interior state'
        raise ValueError(msg)
    return speed


def _exponential_branch(
    wall: ExponentialWaveSpeedWallLaw, speed: float, mach: float, velocity_sign: int
) -> Callable[[float], bool]:
    sqrt_kappa = wall.reference_wave_speed / speed
    kappa_scale = (wall.alpha / 2 / sqrt_kappa) / sqrt_kappa
    require_finite(kappa_scale=kappa_scale)
    turning_point = (1 / kappa_scale - velocity_sign * mach) / 2 if kappa_scale else inf

    def mach_on_branch(shift: float) -> float:
        return (mach + velocity_sign * shift) * (1 - kappa_scale * shift)

    def connected(shift: float) -> bool:
        if 1 - kappa_scale * shift <= 0 or not abs(mach_on_branch(shift)) < 1:
            return False
        # The Mach number is quadratic in x. Its turning point can separate two subcritical regions.
        return not (
            min(0, shift) < turning_point < max(0, shift)
            and abs(mach_on_branch(turning_point)) >= 1
        )

    return connected


def _square_root_branch(mach: float, velocity_sign: int) -> Callable[[float], bool]:
    # With Phi = 4(c - c0), the subcritical interval is bounded by linear inequalities.
    return lambda shift: abs(mach + velocity_sign * shift) < 1 + shift / 4


def _analytic_branch(
    wall: WallLaw, speed: float, mach: float, sign: int
) -> Callable[[float], bool] | None:
    if isinstance(wall, SquareRootWallLaw):
        return _square_root_branch(mach, sign)
    if isinstance(wall, ExponentialWaveSpeedWallLaw):
        return _exponential_branch(wall, speed, mach, sign)
    return None


def _reymond_connected(
    wall: ReymondElasticWallLaw,
    origin: tuple[float, VesselState],
    target: tuple[float, VesselState],
    sign: int,
) -> bool:
    """Certify subcriticality between the states using monotonic area and velocity."""

    def certify(
        left: tuple[float, VesselState], right: tuple[float, VesselState], depth: int
    ) -> bool:
        lo, first = left
        hi, last = right
        compliance = wall.material.compliance_bound(
            lo - wall.external_pressure, hi - wall.external_pressure
        )
        if (
            max(abs(first.velocity), abs(last.velocity)) ** 2 * wall.density * compliance
            < first.area
        ):
            return True
        pressure = lo + (hi - lo) / 2
        if depth == 0 or pressure in (lo, hi):
            return False
        area = wall.area(pressure)
        velocity = first.velocity + sign * wall.characteristic_change(lo, pressure)
        if abs(velocity) >= wall.speed_at_pressure(area, pressure):
            return False
        middle = pressure, VesselState(area, area * velocity)
        return certify(left, middle, depth - 1) and certify(middle, right, depth - 1)

    left, right = (origin, target) if origin[0] <= target[0] else (target, origin)
    return certify(left, right, _BRANCH_SUBDIVISIONS)


def branch_states(
    wall: WallLaw, interior: VesselState, end: VesselEnd, speed: float
) -> Callable[[float], VesselState | None]:
    velocity = interior.velocity
    mach = velocity / speed
    velocity_sign = 1 if end is VesselEnd.INLET else -1
    integral = wall.characteristic_integral(interior.area)
    connected = _analytic_branch(wall, speed, mach, velocity_sign)
    origin_pressure = wall.pressure(interior.area) if connected is None else 0.0

    def state_at_shift(shift: float) -> VesselState | None:
        if shift == 0:
            return interior
        if connected is not None and not connected(shift):
            return None
        try:
            area = wall.area_from_characteristic_integral(integral + speed * shift)
            branch_velocity = velocity + velocity_sign * speed * shift
            state = VesselState(area, area * branch_velocity)
            if isinstance(wall, ReymondElasticWallLaw) and not _reymond_connected(
                wall, (origin_pressure, interior), (wall.pressure(area), state), velocity_sign
            ):
                return None
        except ValueError:
            return None
        return state

    return state_at_shift


class PressureBranch(NamedTuple):
    """Origin data and a pressure evaluator on the connected characteristic."""

    pressure: float
    speed: float
    sample: Callable[[float], tuple[VesselState, float] | None]


def pressure_branch(wall: WallLaw, interior: VesselState, end: VesselEnd) -> PressureBranch:
    """Evaluate pressure states on the same connected branch used by the bracketed solve."""
    sign = 1 if end is VesselEnd.INLET else -1
    origin_pressure = wall.pressure(interior.area)
    if isinstance(wall, ReymondElasticWallLaw):
        speed = wall.speed_at_pressure(interior.area, origin_pressure)
        if not abs(interior.velocity) < speed:
            msg = f'{end.value} boundary requires a subcritical interior state'
            raise ValueError(msg)
        density_compliance_bound = wall.density * wall.material.maximum_compliance
    else:
        speed = subcritical_speed(wall, interior, end)
        density_compliance_bound = 0.0
    origin_velocity = interior.velocity
    analytic = _analytic_branch(wall, speed, origin_velocity / speed, sign)
    origin_integral = wall.characteristic_integral(interior.area) if analytic else 0.0

    def sample(pressure: float) -> tuple[VesselState, float] | None:
        if pressure == origin_pressure:
            return interior, speed
        try:
            area = wall.area(pressure)
            if isinstance(wall, ReymondElasticWallLaw):
                increment = wall.characteristic_change(origin_pressure, pressure)
                wave_speed = wall.speed_at_pressure(area, pressure)
            else:
                increment = wall.characteristic_integral(area) - origin_integral
                wave_speed = wall.wave_speed(area)
            velocity = origin_velocity + sign * increment
            if abs(velocity) >= wave_speed or (analytic and not analytic(increment / speed)):
                return None
            state = VesselState(area, area * velocity)
            if (
                isinstance(wall, ReymondElasticWallLaw)
                and max(abs(origin_velocity), abs(velocity)) ** 2 * density_compliance_bound
                >= min(interior.area, area)
                and not _reymond_connected(
                    wall, (origin_pressure, interior), (pressure, state), sign
                )
            ):
                return None
        except ValueError:
            return None
        return state, wave_speed

    return PressureBranch(origin_pressure, speed, sample)


def solve_boundary_state(
    wall: WallLaw,
    interior: VesselState,
    end: VesselEnd,
    residual: Callable[[VesselState], float],
) -> VesselState:
    """Find the zero of an increasing residual on the connected subcritical branch."""
    speed = subcritical_speed(wall, interior, end)
    initial_residual = residual(interior)
    require_finite(boundary_residual=initial_residual)
    if initial_residual == 0:
        return interior
    state_at_shift = branch_states(wall, interior, end, speed)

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

    state = _bisect_boundary_residual(interior, initial_residual, sample)
    if state is None or not abs(state.velocity) < wall.wave_speed(state.area):
        msg = f'{end.value} condition has no solution on the connected subcritical branch'
        raise ValueError(msg)
    return state


def pressure_flow_state(
    wall: WallLaw,
    interior: VesselState,
    end: VesselEnd,
    pressure_offset: float,
    impedance: float,
) -> VesselState:
    """Solve a linear pressure-flow line on a subcritical characteristic."""
    sign = 1 if end is VesselEnd.INLET else -1
    origin_pressure, _, sample = pressure_branch(wall, interior, end)
    pressure = origin_pressure
    tolerance = 2e-13 * max(abs(pressure), abs(pressure_offset), 1.0)
    for _ in range(_NEWTON_STEPS):
        candidate = sample(pressure)
        if candidate is None:
            break
        state, speed = candidate
        residual = pressure - pressure_offset + sign * impedance * state.flow
        if abs(residual) <= tolerance:
            return state
        derivative = 1 + impedance * state.area / (wall.density * speed) * (
            1 + sign * state.velocity / speed
        )
        pressure -= residual / derivative

    return solve_boundary_state(
        wall,
        interior,
        end,
        lambda state: wall.pressure(state.area) - pressure_offset + sign * impedance * state.flow,
    )

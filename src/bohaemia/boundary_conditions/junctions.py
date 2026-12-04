"""Lossless characteristic coupling at subcritical arterial junctions."""

from dataclasses import dataclass
from math import fsum, isfinite, nextafter, sqrt
from sys import float_info
from typing import TYPE_CHECKING, NamedTuple

from bohaemia.boundary_conditions._subcritical import (
    SUBCRITICAL_SHIFT_LIMIT,
    branch_states,
    subcritical_speed,
)
from bohaemia.vessel.characteristics import VesselEnd
from bohaemia.vessel.state import VesselState
from bohaemia.vessel.wall import ReymondElasticWallLaw, SquareRootWallLaw

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping

    from bohaemia.discretisation import ConservedPair, ElasticFiniteVolume

_MIN_ENDPOINTS = 2
_ROOT_STEPS = 80
_FLOW_ROUNDOFF = 128 * float_info.epsilon
_LOCAL_NEWTON_STEPS = 8


@dataclass(frozen=True, slots=True)
class JunctionEndpoint:
    """End, local wall operator and adjacent cell state projected to the boundary."""

    end: VesselEnd
    operator: ElasticFiniteVolume
    state: VesselState


@dataclass(frozen=True, slots=True)
class NetworkJunction:
    """Solve fluxes at one node from a common time and its incident endpoints.

    The callback returns one flux per vessel, keyed by vessel identifier.
    Each flux follows the orientation of its own vessel.
    """

    fluxes: Callable[[float, Mapping[str, JunctionEndpoint]], Mapping[str, ConservedPair]]
    states: Callable[[Mapping[str, JunctionEndpoint]], Mapping[str, VesselState]] | None = None


class _PressureSample(NamedTuple):
    shift: float
    pressure: float
    state: VesselState


def _branch_limit(
    sample: Callable[[float], _PressureSample | None], origin: _PressureSample, direction: int
) -> _PressureSample:
    inside = origin
    outside = direction * SUBCRITICAL_SHIFT_LIMIT
    for _ in range(_ROOT_STEPS):
        middle = (inside.shift + outside) / 2
        if middle in (inside.shift, outside):
            break
        candidate = sample(middle)
        if candidate is None:
            outside = middle
        else:
            inside = candidate
    return inside


@dataclass(frozen=True, slots=True)
class _PressureBranch:
    endpoint: JunctionEndpoint
    origin: _PressureSample
    lower: _PressureSample
    upper: _PressureSample
    sample: Callable[[float], _PressureSample | None]
    reference_speed: float
    pressure_to_shift: Callable[[float], float] | None = None
    static_pressure: bool = False

    @property
    def outward_sign(self) -> int:
        return 1 if self.endpoint.end is VesselEnd.INLET else -1

    def state_at_pressure(self, pressure: float) -> VesselState:
        if pressure == self.origin.pressure:
            return self.origin.state
        lower, upper = (
            (self.lower, self.origin)
            if pressure < self.origin.pressure
            else (self.origin, self.upper)
        )
        if pressure == lower.pressure:
            return lower.state
        if pressure == upper.pressure:
            return upper.state
        if self.pressure_to_shift is not None:
            exact = self.sample(self.pressure_to_shift(pressure))
            if exact is not None:
                return exact.state
        if self.static_pressure:
            wall = self.endpoint.operator.wall
            area = wall.area(pressure)
            increment = wall.characteristic_integral(area) - wall.characteristic_integral(
                self.origin.state.area
            )
            return VesselState(
                area, area * (self.origin.state.velocity + self.outward_sign * increment)
            )
        return self._bisect_pressure(pressure, lower, upper)

    def _bisect_pressure(
        self, pressure: float, lower: _PressureSample, upper: _PressureSample
    ) -> VesselState:
        lower_shift, upper_shift = lower.shift, upper.shift
        for _ in range(_ROOT_STEPS):
            shift = (lower_shift + upper_shift) / 2
            if shift in (lower_shift, upper_shift):
                break
            middle = self.sample(shift)
            # Reconstructing area and velocity can round a near-sonic sample past the limit.
            if middle is None:
                if shift < 0:
                    lower_shift = shift
                else:
                    upper_shift = shift
                continue
            if middle.pressure == pressure:
                return middle.state
            if middle.pressure < pressure:
                lower = middle
                lower_shift = shift
            else:
                upper = middle
                upper_shift = shift
        return min((lower, upper), key=lambda item: abs(item.pressure - pressure)).state


def _square_root_inverse(
    origin: _PressureSample,
    speed: float,
    density: float,
    end: VesselEnd,
) -> Callable[[float], float]:
    # In units of rho*c_i², the total pressure increment is b*x + (5/8)*x².
    sign = 1 if end is VesselEnd.INLET else -1
    linear = 1 + sign * origin.state.velocity / speed
    scale = density * speed * speed

    def invert(pressure: float) -> float:
        change = (pressure - origin.pressure) / scale
        discriminant = linear * linear + 2.5 * change
        return 2 * change / (linear + sqrt(max(0.0, discriminant)))

    return invert


def _square_root_static_inverse(origin: _PressureSample, scale: float) -> Callable[[float], float]:
    def invert(pressure: float) -> float:
        change = (pressure - origin.pressure) / scale
        return 2 * change / (1 + sqrt(max(0.0, 1 + change / 2)))

    return invert


def _square_root_limits(
    sample: Callable[[float], _PressureSample | None],
    origin: _PressureSample,
    speed: float,
    end: VesselEnd,
) -> tuple[_PressureSample, _PressureSample]:
    sign = 1 if end is VesselEnd.INLET else -1
    mach = sign * origin.state.velocity / speed
    lower, upper = -(1 + mach) / 1.25, (1 - mach) / 0.75

    def near_sonic(limit: float, direction: int) -> _PressureSample:
        for _ in range(8):
            limit = nextafter(limit, 0.0)
            candidate = sample(limit)
            if candidate is not None:
                return candidate
        return _branch_limit(sample, origin, direction)

    return near_sonic(lower, -1), near_sonic(upper, 1)


def _pressure_branch(endpoint: JunctionEndpoint, *, static_pressure: bool) -> _PressureBranch:
    wall = endpoint.operator.wall
    interior = endpoint.state
    speed = subcritical_speed(wall, interior, endpoint.end)
    state_at_shift = branch_states(wall, interior, endpoint.end, speed)

    def sample(shift: float) -> _PressureSample | None:
        state = state_at_shift(shift)
        if state is None or abs(state.velocity) >= wall.wave_speed(state.area):
            return None
        pressure = wall.pressure(state.area)
        if not static_pressure:
            pressure += wall.density / 2 * state.velocity * state.velocity
        if not isfinite(pressure):
            return None
        return _PressureSample(shift, pressure, state)

    origin = sample(0.0)
    if origin is None:
        msg = 'interior junction pressure must be finite'
        raise ValueError(msg)
    if isinstance(wall, SquareRootWallLaw) and 0 < wall.density * speed * speed < float_info.max:
        lower, upper = _square_root_limits(sample, origin, speed, endpoint.end)
        inverse = (
            _square_root_static_inverse(origin, wall.density * speed * speed)
            if static_pressure
            else _square_root_inverse(origin, speed, wall.density, endpoint.end)
        )
        return _PressureBranch(endpoint, origin, lower, upper, sample, speed, inverse)
    return _PressureBranch(
        endpoint,
        origin,
        _branch_limit(sample, origin, -1),
        _branch_limit(sample, origin, 1),
        sample,
        speed,
        static_pressure=static_pressure,
    )


def _states_at_pressure(
    branches: Mapping[str, _PressureBranch], pressure: float
) -> tuple[dict[str, VesselState], float]:
    states = {name: branch.state_at_pressure(pressure) for name, branch in branches.items()}
    flow_balance = fsum(branches[name].outward_sign * state.flow for name, state in states.items())
    return states, flow_balance


def _flow_pressure_derivative(
    branches: Mapping[str, _PressureBranch],
    states: Mapping[str, VesselState],
    *,
    static_pressure: bool,
) -> float:
    # Along each characteristic, d(outward Q)/d(total pressure) = A/(rho*c).
    derivatives = []
    for name, state in states.items():
        wall = branches[name].endpoint.operator.wall
        speed = wall.wave_speed(state.area)
        derivative = state.area / wall.density / speed
        if static_pressure:
            derivative *= 1 + branches[name].outward_sign * state.velocity / speed
        derivatives.append(derivative)
    return fsum(derivatives)


def _equal_pressure_states(
    branches: Mapping[str, _PressureBranch], *, static_pressure: bool
) -> dict[str, VesselState]:
    lower = max(branch.lower.pressure for branch in branches.values())
    upper = min(branch.upper.pressure for branch in branches.values())
    if lower > upper:
        kind = 'static' if static_pressure else 'total'
        msg = f'no common subcritical {kind}-pressure range for vessels {sorted(branches)}'
        raise ValueError(msg)

    tolerance = _FLOW_ROUNDOFF * fsum(
        branch.origin.state.area * branch.reference_speed for branch in branches.values()
    )
    for pressure, direction in ((lower, 1), (upper, -1)):
        states, balance = _states_at_pressure(branches, pressure)
        if abs(balance) <= tolerance:
            return states
        if direction * balance > 0:
            msg = f'no flow balance on the common subcritical branch for vessels {sorted(branches)}'
            raise ValueError(msg)

    pressure = min(upper, max(lower, next(iter(branches.values())).origin.pressure))
    for _ in range(_ROOT_STEPS):
        states, balance = _states_at_pressure(branches, pressure)
        if abs(balance) <= tolerance:
            return states
        if balance < 0:
            lower = pressure
        else:
            upper = pressure
        slope = _flow_pressure_derivative(branches, states, static_pressure=static_pressure)
        candidate = pressure - balance / slope if slope > 0 else pressure
        pressure = candidate if lower < candidate < upper else lower / 2 + upper / 2
        if pressure in (lower, upper):
            break

    msg = f'junction flow balance did not converge for vessels {sorted(branches)}'
    raise ValueError(msg)


def _local_static_states(
    endpoints: Mapping[str, JunctionEndpoint],
) -> dict[str, VesselState] | None:
    """Start with a local pressure solve before constructing full sonic brackets."""
    data = []
    for name, endpoint in endpoints.items():
        wall, state = endpoint.operator.wall, endpoint.state
        speed = wall.wave_speed(state.area)
        if not abs(state.velocity) < speed:
            return None
        sign = 1 if endpoint.end is VesselEnd.INLET else -1
        origin_pressure = wall.pressure(state.area)
        origin_integral = (
            0.0
            if isinstance(wall, ReymondElasticWallLaw)
            else wall.characteristic_integral(state.area)
        )
        data.append(
            (name, wall, sign, state.velocity, origin_pressure, origin_integral, state.area * speed)
        )

    pressure = data[0][4]
    tolerance = _FLOW_ROUNDOFF * fsum(row[-1] for row in data)
    for _ in range(_LOCAL_NEWTON_STEPS):
        states = {}
        flows, derivatives = [], []
        for name, wall, sign, origin_velocity, origin_pressure, origin_integral, _ in data:
            try:
                area = wall.area(pressure)
                if isinstance(wall, ReymondElasticWallLaw):
                    increment = wall.characteristic_change(origin_pressure, pressure)
                    speed = wall.speed_at_pressure(area, pressure)
                else:
                    increment = wall.characteristic_integral(area) - origin_integral
                    speed = wall.wave_speed(area)
                velocity = origin_velocity + sign * increment
            except ValueError:
                return None
            if abs(velocity) >= speed:
                return None
            state = VesselState(area, area * velocity)
            states[name] = state
            flows.append(sign * state.flow)
            derivatives.append(area / (wall.density * speed) * (1 + sign * velocity / speed))
        balance = fsum(flows)
        if abs(balance) <= tolerance:
            return states
        pressure -= balance / fsum(derivatives)
    return None


def lossless_junction_states(
    endpoints: Mapping[str, JunctionEndpoint], *, static_pressure: bool = False
) -> dict[str, VesselState]:
    """Recover lossless junction states on the subcritical branches containing the interior states.

    Preserve the characteristic arriving from each vessel, balance signed volume flow and
    enforce continuity of total pressure by default. Use static pressure for the junction
    condition of Reymond et al. (2009). All wall laws must use a common pressure datum.
    """
    if len(endpoints) < _MIN_ENDPOINTS:
        msg = 'a lossless junction requires at least two vessel endpoints'
        raise ValueError(msg)
    if static_pressure and (states := _local_static_states(endpoints)) is not None:
        return states
    branches = {}
    for name, endpoint in endpoints.items():
        try:
            branches[name] = _pressure_branch(endpoint, static_pressure=static_pressure)
        except ValueError as error:
            msg = f'vessel {name!r} {endpoint.end.value}: {error}'
            raise ValueError(msg) from error
    return _equal_pressure_states(branches, static_pressure=static_pressure)


def lossless_junction_fluxes(
    _time: float, endpoints: Mapping[str, JunctionEndpoint]
) -> dict[str, ConservedPair]:
    """Return the physical fluxes of the lossless states for a network junction callback."""
    states = lossless_junction_states(endpoints)
    return {
        name: endpoint.operator.physical_flux(states[name]) for name, endpoint in endpoints.items()
    }


def static_pressure_junction_fluxes(
    _time: float, endpoints: Mapping[str, JunctionEndpoint]
) -> dict[str, ConservedPair]:
    """Return the fluxes for a junction with a common static pressure."""
    states = static_pressure_junction_states(endpoints)
    return {
        name: endpoint.operator.physical_flux(states[name]) for name, endpoint in endpoints.items()
    }


def static_pressure_junction_states(
    endpoints: Mapping[str, JunctionEndpoint],
) -> dict[str, VesselState]:
    """Resolve each vessel at the common static pressure."""
    return lossless_junction_states(endpoints, static_pressure=True)

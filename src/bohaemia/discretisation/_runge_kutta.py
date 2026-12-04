"""Third-order explicit and additive Runge-Kutta integration."""

from bisect import bisect_right
from dataclasses import dataclass
from math import inf, nextafter, ulp
from typing import TYPE_CHECKING

from bohaemia._periodic import cycle_index
from bohaemia.discretisation._stepping import next_time

if TYPE_CHECKING:
    from collections.abc import Callable, Sequence


class ExplicitStepLimitError(ValueError):
    """A stage requires a shorter step to meet an explicit stability limit."""

    def __init__(self, limit: float) -> None:
        """Store the limit in seconds so the step controller can retry."""
        super().__init__(f'explicit stage requires a timestep of at most {limit:g} s')
        self.limit = limit


@dataclass(frozen=True, slots=True)
class TimeKnots:
    """Known interval boundaries of a tabulated or periodic signal."""

    times: tuple[float, ...]
    period: float | None = None

    def next_after(self, time: float) -> float:
        """Return the next representable knot strictly after time."""
        period = self.period
        if period is None:
            index = bisect_right(self.times, time)
            return self.times[index] if index < len(self.times) else inf
        index = cycle_index(time, period)
        for cycle in (index * period, (index + 1) * period):
            for knot in self.times:
                candidate = cycle + knot
                if candidate > time:
                    return candidate
        return inf


@dataclass(frozen=True, slots=True)
class Tableau:
    """Stage times, explicit and implicit coefficients, and common output weights."""

    times: tuple[float, ...]
    explicit: tuple[tuple[float, ...], ...]
    implicit: tuple[tuple[float, ...], ...]
    weights: tuple[float, ...]


SSPRK3 = Tableau(
    (0, 1, 0.5),
    ((), (1,), (0.25, 0.25)),
    ((), (0,), (0, 0)),
    (1 / 6, 1 / 6, 2 / 3),
)

# Kennedy and Carpenter's ARK3(2)4L[2]SA coefficients. See the SUNDIALS
# ARK324L2SA ERK and DIRK Butcher tables.
_GAMMA = 1767732205903 / 4055673282236
_ARK_WEIGHTS = (
    1471266399579 / 7840856788654,
    -4482444167858 / 7529755066697,
    11266239266428 / 11593286722821,
    _GAMMA,
)
ARK3 = Tableau(
    (0, 2 * _GAMMA, 0.6, 1),
    (
        (),
        (2 * _GAMMA,),
        (5535828885825 / 10492691773637, 788022342437 / 10882634858940),
        (
            6485989280629 / 16251701735622,
            -4246266847089 / 9704473918619,
            10755448449292 / 10357097424841,
        ),
    ),
    (
        (0,),
        (_GAMMA, _GAMMA),
        (2746238789719 / 10658868560708, -640167445237 / 6845629431997, _GAMMA),
        _ARK_WEIGHTS,
    ),
    _ARK_WEIGHTS,
)


def step[S, R, M](
    tableau: Tableau,
    interval: tuple[float, float],
    predict: Callable[[float, Sequence[tuple[float, R]]], S],
    evaluate: Callable[[S, float], tuple[R, R, M]],
) -> tuple[S, tuple[tuple[float, M], ...]]:
    """Advance one step using the caller's state algebra and diagonal stage solver."""
    start, end = interval
    dt = end - start
    explicit: list[R] = []
    implicit: list[R] = []
    metadata = []
    for i, fraction in enumerate(tableau.times):
        row = tableau.implicit[i]
        terms = [
            (dt * weight, rate)
            for coefficients, rates in ((tableau.explicit[i], explicit), (row[:i], implicit))
            for weight, rate in zip(coefficients, rates, strict=True)
            if weight
        ]
        # Evaluate the endpoint stage from inside the interval when a signal
        # changes branch at the accepted endpoint.
        time = nextafter(end, start) if fraction == 1 else start + fraction * dt
        diagonal = dt * row[i] if len(row) > i else 0.0
        transport, stiff, info = evaluate(predict(time, terms), diagonal)
        explicit.append(transport)
        implicit.append(stiff)
        metadata.append((tableau.weights[i], info))
    terms = [
        (dt * weight, rate)
        for rates in (explicit, implicit)
        for weight, rate in zip(tableau.weights, rates, strict=True)
        if weight
    ]
    return predict(end, terms), tuple(metadata)


def accept_step[R](
    start: float,
    end: float,
    attempt: Callable[[float], R],
    surfaces: Callable[[R], Sequence[float]],
    initial_surfaces: Sequence[float] = (),
) -> R:
    """Retry inadmissible stages and locate the first bracketed switch."""
    for _ in range(20):
        try:
            candidate = attempt(end)
            break
        except ExplicitStepLimitError as error:
            # Leave room for the reconstructed speeds to change on the retry.
            limit = min(error.limit, 0.9 * (end - start))
            end = next_time(start, end, limit)
        except ValueError:
            reduced = start + (end - start) / 2
            if reduced in (start, end):
                raise
            end = reduced
    else:
        candidate = attempt(end)

    def crosses(result: R) -> bool:
        return any(
            old and (old < 0 <= new or new <= 0 < old)
            for old, new in zip(initial_surfaces, surfaces(result), strict=True)
        )

    if not initial_surfaces or not crosses(candidate):
        return candidate
    lower = start
    tolerance = max(8 * ulp(end), (end - start) * 1e-9)
    while end - lower > tolerance:
        midpoint = lower + (end - lower) / 2
        try:
            trial = attempt(midpoint)
        except ValueError:
            return accept_step(start, midpoint, attempt, surfaces, initial_surfaces)
        if crosses(trial):
            end, candidate = midpoint, trial
        else:
            lower = midpoint
    return candidate

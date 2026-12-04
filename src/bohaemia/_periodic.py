"""Use the same representable cycle boundaries for signals and integration."""

from math import floor


def cycle_index(time: float, period: float) -> int:
    """Return the index of the rounded cycle containing time."""
    index = floor(time / period)
    if index * period > time:
        return index - 1
    if (index + 1) * period <= time:
        return index + 1
    return index


def phase_time(time: float, period: float) -> float:
    """Return elapsed time since the start of the representable cycle."""
    return time - cycle_index(time, period) * period

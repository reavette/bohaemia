"""Validation shared by the vessel and solver inputs."""

from math import isfinite


def require_finite(value: float, name: str, *, positive: bool = False) -> None:
    """Require a finite value and optionally require it to be strictly positive."""
    if isfinite(value) and (not positive or value > 0):
        return
    requirement = 'finite and positive' if positive else 'finite'
    msg = f'{name} must be {requirement}'
    raise ValueError(msg)

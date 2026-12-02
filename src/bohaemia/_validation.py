"""Validation shared by the vessel and solver inputs."""

from math import isfinite


def require_finite(*, positive: bool = False, **values: float) -> None:
    """Validate named values for finiteness and, optionally, strict positivity."""
    for name, value in values.items():
        if not isfinite(value) or (positive and value <= 0):
            requirement = 'finite and positive' if positive else 'finite'
            msg = f'{name} must be {requirement}'
            raise ValueError(msg)

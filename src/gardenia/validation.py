"""Shared scalar validation at the public input boundaries."""

import math
from numbers import Real


def finite_real(name: str, value: object) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a real number")
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite")
    return float(value)


def positive_real(name: str, value: object) -> float:
    number = finite_real(name, value)
    if number <= 0:
        raise ValueError(f"{name} must be positive")
    return number

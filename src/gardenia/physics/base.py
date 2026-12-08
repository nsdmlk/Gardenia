"""The solver's sole model interface."""

from typing import Protocol


class ScalarModel(Protocol):
    def __call__(self, s: float, w: float) -> float:
        """Return dw/ds in metres per unit of dimensionless time s."""
        ...

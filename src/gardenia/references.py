"""Optional analytical evidence, independent of the scalar RHS contract."""

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from gardenia.validation import positive_real


@dataclass(frozen=True)
class AnalyticalReference:
    event_time: Callable[[float, float], float | None] | None = None
    trajectory: Callable[[np.ndarray, float], np.ndarray] | None = None

    def __post_init__(self):
        for name in ("event_time", "trajectory"):
            value = getattr(self, name)
            if value is not None and not callable(value):
                raise ValueError(f"reference {name} must be callable or None")

    def event(self, w0: float, w_stop: float) -> float | None:
        if self.event_time is None:
            return None
        value = self.event_time(w0, w_stop)
        # None explicitly means that the reference predicts no event.
        return None if value is None else positive_real("reference event time", value)

    def trajectory_error(self, times, widths, w0) -> float | None:
        if self.trajectory is None:
            return None
        exact = np.asarray(self.trajectory(times, w0), dtype=float)
        if exact.shape != times.shape or not np.all(np.isfinite(exact)):
            raise ValueError("reference trajectory must be finite and match the output grid")
        error = float(np.max(np.abs(widths - exact)))
        if not np.isfinite(error):
            raise ValueError("reference trajectory error must be finite")
        return error

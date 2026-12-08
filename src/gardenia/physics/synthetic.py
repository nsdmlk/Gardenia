"""Analytical test problems, with continuation to all real trial states."""

from dataclasses import dataclass
import math

import numpy as np

from gardenia.validation import positive_real


@dataclass(frozen=True)
class ConstantDecay:
    k: float

    def __post_init__(self):
        object.__setattr__(self, "k", positive_real("k", self.k))

    def __call__(self, s: float, w: float) -> float:
        return -self.k

    def exact(self, s: np.ndarray, w0: float) -> np.ndarray:
        return w0 - self.k * s

    def event_time(self, w0: float, w_stop: float) -> float:
        return (w0 - w_stop) / self.k


@dataclass(frozen=True)
class ExponentialDecay:
    k: float

    def __post_init__(self):
        object.__setattr__(self, "k", positive_real("k", self.k))

    def __call__(self, s: float, w: float) -> float:
        return -self.k * w

    def exact(self, s: np.ndarray, w0: float) -> np.ndarray:
        return w0 * np.exp(-self.k * s)

    def event_time(self, w0: float, w_stop: float) -> float:
        return (math.log(w0) - math.log(w_stop)) / self.k


@dataclass(frozen=True)
class ConstantState:
    def __call__(self, s: float, w: float) -> float:
        return 0.0

    def exact(self, s: np.ndarray, w0: float) -> np.ndarray:
        return np.full_like(s, w0)

    def event_time(self, w0: float, w_stop: float) -> None:
        return None


@dataclass(frozen=True)
class LinearGrowth:
    k: float

    def __post_init__(self):
        object.__setattr__(self, "k", positive_real("k", self.k))

    def __call__(self, s: float, w: float) -> float:
        return self.k

    def exact(self, s: np.ndarray, w0: float) -> np.ndarray:
        return w0 + self.k * s

    def event_time(self, w0: float, w_stop: float) -> None:
        return None


SYNTHETIC_MODELS = {
    "constant_decay": ConstantDecay,
    "exponential_decay": ExponentialDecay,
    "constant_state": ConstantState,
    "linear_growth": LinearGrowth,
}

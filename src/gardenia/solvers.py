"""Scalar RK45 integration with a terminal downward threshold event."""

from dataclasses import dataclass, replace, field
from collections.abc import Callable
from numbers import Integral
from typing import Literal

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

from gardenia.physics.base import ScalarModel
from gardenia.validation import finite_real, positive_real


@dataclass(frozen=True)
class SolverSettings:
    w0_m: float
    w_stop_m: float
    s_end: float
    rtol: float = 1e-8
    atol_m: float = 1e-10
    max_step_norm: float = 0.1
    output_points: int = 201

    def __post_init__(self):
        for name in ("w0_m", "w_stop_m", "s_end", "rtol", "atol_m", "max_step_norm"):
            object.__setattr__(self, name, positive_real(name, getattr(self, name)))
        if self.w0_m <= self.w_stop_m:
            raise ValueError("w0_m must exceed w_stop_m")
        if isinstance(self.output_points, bool) or not isinstance(self.output_points, Integral):
            raise ValueError("output_points must be an integer")
        if self.output_points < 2:
            raise ValueError("output_points must be at least 2")
        object.__setattr__(self, "output_points", int(self.output_points))


@dataclass(frozen=True)
class SolveResult:
    s: NDArray[np.float64]
    w_m: NDArray[np.float64]
    status: Literal["event_reached", "horizon_reached", "solver_failed"]
    stop_s: float | None
    nfev: int
    message: str
    settings: SolverSettings
    dense: Callable | None = field(default=None, repr=False, compare=False)


def solve(model: ScalarModel, settings: SolverSettings) -> SolveResult:
    """Integrate from zero; sample only within the returned solution interval.

    If a model raises, solve_ivp exposes no accepted partial solution. In that
    case the result contains only the known initial point and the diagnostic.
    """
    if not callable(model):
        raise ValueError("model must be callable")
    if not isinstance(settings, SolverSettings):
        raise ValueError("settings must be SolverSettings")

    # SciPy applies this floor internally. Record the effective tolerance.
    settings = replace(settings, rtol=max(settings.rtol, 100 * np.finfo(float).eps))
    evaluations = 0

    def derivative(s, y):
        nonlocal evaluations
        evaluations += 1
        w = finite_real("trial state", y[0])
        return [finite_real("model derivative", model(float(s), w))]

    def threshold(s, y):
        return y[0] - settings.w_stop_m

    threshold.terminal = True
    threshold.direction = -1

    try:
        solution = solve_ivp(
            derivative,
            (0.0, settings.s_end),
            [settings.w0_m],
            method="RK45",
            events=threshold,
            dense_output=True,
            rtol=settings.rtol,
            atol=settings.atol_m,
            max_step=settings.max_step_norm,
        )
    except Exception as error:
        return SolveResult(
            np.array([0.0]), np.array([settings.w0_m]), "solver_failed", None,
            evaluations, f"{type(error).__name__}: {error}", settings,
        )

    stop_s = None
    status = "solver_failed"
    finish = float(solution.t[-1])
    if solution.success:
        status = "horizon_reached"
        if solution.t_events[0].size:
            status = "event_reached"
            stop_s = float(solution.t_events[0][0])
            finish = stop_s

    if finish == 0:
        times = np.array([0.0])
        widths = np.array([settings.w0_m])
    else:
        times = np.linspace(0.0, finish, settings.output_points)
        widths = solution.sol(times)[0]
    if stop_s is not None:
        widths[-1] = solution.y_events[0][0, 0]
    return SolveResult(times, widths, status, stop_s, evaluations, solution.message, settings, solution.sol)

"""Continuous state across a prescribed switch, using the unchanged scalar solver."""
from dataclasses import dataclass, replace

import numpy as np

from gardenia.solvers import SolverSettings, SolveResult, solve
from gardenia.validation import finite_real


@dataclass(frozen=True)
class SwitchedResult:
    trajectory: SolveResult
    status: str
    s_on: float
    w_at_on_m: float | None
    segments: tuple[SolveResult, ...]


def solve_switched(off, on, settings: SolverSettings, s_on: float) -> SwitchedResult:
    s_on = finite_real('s_on', s_on)
    if not 0 <= s_on < settings.s_end:
        raise ValueError('Require 0 <= s_on < s_end')
    if s_on == 0:
        active = solve(on, settings)
        return SwitchedResult(active, active.status, s_on, settings.w0_m, (active,))

    free = solve(off, replace(settings, s_end=s_on))
    if free.status == 'event_reached':
        # An event at the right endpoint belongs to the free segment too.
        at_on = float(free.w_m[-1]) if free.stop_s == s_on else None
        return SwitchedResult(free, 'event_before_on', s_on, at_on, (free,))
    if free.status == 'solver_failed':
        return SwitchedResult(free, free.status, s_on, None, (free,))

    w_on = float(free.w_m[-1])
    # Resolve an endpoint root within floating-point roundoff, not solver rtol.
    roundoff = 8 * np.finfo(float).eps * max(settings.w0_m, settings.w_stop_m)
    if abs(w_on - settings.w_stop_m) <= roundoff and off(s_on, w_on) < 0:
        free = replace(free, status='event_reached', stop_s=s_on,
                       message='Downward threshold at switch (floating-point endpoint roundoff)')
        return SwitchedResult(free, 'event_before_on', s_on, w_on, (free,))

    active = solve(lambda local_s, w: on(local_s + s_on, w),
                   replace(settings, w0_m=w_on, s_end=settings.s_end-s_on))
    combined = SolveResult(
        np.concatenate((free.s, active.s[1:]+s_on)),
        np.concatenate((free.w_m, active.w_m[1:])),
        active.status, None if active.stop_s is None else active.stop_s+s_on,
        free.nfev+active.nfev, f'free: {free.message}; active: {active.message}',
        replace(settings, rtol=active.settings.rtol),
    )
    return SwitchedResult(combined, active.status, s_on, w_on, (free, active))

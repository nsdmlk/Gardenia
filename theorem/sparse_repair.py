"""Exact minimum number of edits for two chains, with a continuous clock.

A bit represents an editable cell. Every obstruction forces a choice among
at most four bits. This is a combinatorial solver, not an LP relaxation.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from math import lcm

from .clock_repair import ClockProblem, Witness
from .order import Interval, Scalar, _q, _union


@dataclass(frozen=True)
class SparseFit:
    budget: Q
    changes: int
    offsets: tuple[Interval, ...]
    witness: Witness


def _clauses(gap, u, v, x, y):
    """CNF for removing an order violation by expanding either or both cells."""
    if gap > u + v:
        return (0,)  # immutable cause
    if gap <= min(u, v):
        return (x | y,)
    if gap > max(u, v):
        return (x, y)
    return (x,) if gap <= u else (y,)


def _minimum_mask(clauses, limit=None):
    """Minimum hitting set. Equal-cost answers need not be unique."""
    if 0 in clauses:
        return None
    # Discard clauses implied by smaller clauses. At most 15 proper subsets.
    minimal = []
    for mask in clauses:
        sub = (mask - 1) & mask
        while sub and sub not in clauses:
            sub = (sub - 1) & mask
        if not sub:
            minimal.append(mask)
    minimal.sort(key=lambda val: (val.bit_count(), val))

    @cache
    def visit(rest, remaining):
        if not rest:
            return 0
        if not remaining:
            return None
        options = rest[0]
        best = None
        while options:
            bit = options & -options
            options ^= bit
            tail = visit(tuple(m for m in rest if not (m & bit)), remaining - 1)
            if tail is None:
                continue
            chosen = bit | tail
            if best is None or chosen.bit_count() < best.bit_count():
                best = chosen
        return best

    return visit(tuple(minimal), len(minimal) if limit is None else limit)


class _Sweep:
    """At fixed budget all clock events lie on one rational lattice."""

    def __init__(self, problem, e, windows):
        self.problem = problem
        events = {point for window in windows for point in window}
        self.base = set()
        self.cross = []
        n, m = problem.n, problem.m
        self.forward, self.backward = set(), set()
        for a, b in problem.before:
            if a < n <= b:
                self.forward.add((a, b))
            if b < n <= a:
                self.backward.add((b, a))
        for a, b, j, d, sx, sy in problem.internal:
            if d < 0:
                self.base.update(_clauses(-d, e*sx, e*sy, 1 << (a*m+j), 1 << (b*m+j)))
        raw = []
        for a, b, j, d, sx, sy in problem.cross:
            u, v = e*sx, e*sy
            raw.append((a, b, d, u, v, 1 << (a*m+j), 1 << (b*m+j)))
            for half in (0, u, v, u + v):
                for c in (d - half, d + half):
                    if problem.lower <= c <= problem.upper:
                        events.add(c)
        # Times two also represents one midpoint per open interval exactly.
        self.unit = 2 * lcm(*(v.denominator for row in raw for v in row[2:5]),
                            *(c.denominator for c in events))
        for a, b, d, u, v, x, y in raw:
            self.cross.append((a, b, int(d*self.unit), int(u*self.unit),
                               int(v*self.unit), x, y))
        self.windows = [tuple(int(c*self.unit) for c in sorted(events) if a <= c <= b)
                        for a, b in windows]

    def solve(self, clock, limit=None):
        forward = {key: {0} for key in self.forward}
        backward = {key: {0} for key in self.backward}
        for a, b, d, u, v, x, y in self.cross:
            if d == clock:
                continue
            table = forward if d > clock else backward
            causes = table.setdefault((a, b), set())
            if 0 not in causes:
                causes.update(_clauses(abs(d-clock), u, v, x, y))
        clauses = self.base.copy()
        for (k, i), rev in backward.items():
            for (t, s), fwd in forward.items():
                if k <= t and s <= i:
                    # At least one of these two opposite edge causes must go.
                    clauses.update(a | b for a in rev for b in fwd)
        return _minimum_mask(clauses, limit)

    def attainable(self, k):
        # Each fixed merge and mask projects to a closed clock interval.
        for points in self.windows:
            for c in points:
                mask = self.solve(c, k)
                if mask is not None and mask.bit_count() <= k:
                    return True
        return False


def fewest(problem: ClockProblem, budget: Scalar | None = None) -> SparseFit | None:
    """Minimize edits and find all minimizing clocks at the supplied budget.

    If budget is omitted, minimize the edit count without a cap. In this case
    the returned budget is a finite safe bound, not a minimized radius.
    """
    e = problem.cap() if budget is None else _q(budget)
    windows = problem.weak_offsets(e)
    if not windows:
        return None
    sweep = _Sweep(problem, e, windows)
    masks = {c: sweep.solve(c) for points in sweep.windows for c in points}
    count, first = min((v.bit_count(), c) for c, v in masks.items() if v is not None)
    best = {c for c, v in masks.items() if v is not None and v.bit_count() == count}
    intervals = [(c, c) for c in best]
    for points in sweep.windows:
        for a, b in zip(points, points[1:]):
            if a in best and b in best:
                mask = sweep.solve((a + b) // 2)
                if mask is not None and mask.bit_count() == count:
                    intervals.append((a, b))
    offsets = _union([(Q(a, sweep.unit), Q(b, sweep.unit)) for a, b in intervals])
    fit = problem.witness(Q(first, sweep.unit), e, editable=masks[first])
    assert fit is not None and len(fit.edits) == count
    return SparseFit(e, count, offsets, fit)


def limited(problem: ClockProblem, k: int, *, cap: Scalar | None = None) -> SparseFit | None:
    """Minimize radius with <=k edits, then edits. Return None if impossible.

    An optional upper bound restricts the search to budgets at most cap.
    Offsets minimize the two objectives in the stated lexicographic order.
    """
    if not isinstance(k, int) or k < 0:
        raise ValueError("Need a nonnegative integer edit limit")
    upper = problem.cap() if cap is None else _q(cap)
    if upper < 0:
        raise ValueError("Negative budget")

    def feasible(e):
        windows = problem.weak_offsets(e)
        return bool(windows) and _Sweep(problem, e, windows).attainable(k)

    if not feasible(upper):
        return None
    low = problem.optimal().radius
    if feasible(low):
        return fewest(problem, low)
    # Narrow the candidate list without assuming a floating-point tolerance.
    while upper > 2 * low and low:
        if feasible(2 * low):
            upper = 2 * low
        else:
            low *= 2
    values = [e for e in problem.candidates(upper, sparse=True) if e > low]
    lo, hi = -1, len(values) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if feasible(values[mid]):
            hi = mid
        else:
            lo = mid
    return fewest(problem, values[hi])

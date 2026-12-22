"""Two ordered series with one unknown clock. Exact finite-sample criteria.

Rows are numbered X first, then Y, from zero. Values in witnesses have the
clock subtracted. See CLOCK_REPAIR.md for the definitions and proofs.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations
from typing import NamedTuple

from .order import Interval, Matrix, Optimum, Rows, Scalar, _matrices, _q, optimize


class Comparison(NamedTuple):
    x: int
    y: int
    j: int
    difference: Q  # second observed value minus first, before clock subtraction
    sx: Q
    sy: Q


class Span(NamedTuple):
    left: Q
    right: Q
    left_closed: bool
    right_closed: bool


@dataclass(frozen=True)
class Witness:
    clock: Q
    groups: tuple[tuple[int, ...], ...]  # one group per assigned state
    fitted: Matrix  # indexed by the original row, not by rank
    edits: tuple[tuple[int, int, Q], ...]  # (row, channel, signed change)


def _components(n, edges):
    """Strong components in topological order, by bit-set transitive closure."""
    reach = [1 << i for i in range(n)]
    for a, b in edges:
        reach[a] |= 1 << b
    for k in range(n):
        for i in range(n):
            if reach[i] & (1 << k):
                reach[i] |= reach[k]
    # Reachability sets coincide inside a component and strictly shrink along
    # arcs between components. Unrelated components may be placed arbitrarily.
    groups = {}
    for i, mask in enumerate(reach):
        groups.setdefault(mask, []).append(i)
    return tuple(tuple(groups[m]) for m in sorted(groups, key=int.bit_count, reverse=True))


def _allowed(lower, upper, forbidden):
    """Remove a union of open intervals, keeping isolated contact points."""
    result = []
    cursor = lower
    for left, right in sorted(forbidden):
        if left >= right or right <= cursor:
            continue
        if left > upper or cursor > upper:
            break
        if cursor <= left:
            result.append((cursor, left))
        cursor = right
    if cursor <= upper:
        result.append((cursor, upper))
    return tuple(result)


class ClockProblem:
    """Independent cell corrections with strictly positive, fixed scales.

    A pair (a,b) in before requires a before b in the merge. The order of
    each series is always preserved. Scales default to one per cell.
    """

    def __init__(self, x: Rows, y: Rows, lower: Scalar, upper: Scalar,
                 *, scales: tuple[Rows, Rows] | None = None, before=()):
        x, y = _matrices((x, y))
        self.n, self.p, self.m = len(x), len(y), len(x[0])
        self.rows = x + y
        self.lower, self.upper = _q(lower), _q(upper)
        if self.lower > self.upper:
            raise ValueError("Empty clock domain")
        if scales is None:
            self.scales = ((Q(1),) * self.m,) * len(self.rows)
        else:
            sx, sy = _matrices(scales)
            if (len(sx) != self.n or len(sy) != self.p or len(sx[0]) != self.m
                    or min(map(min, sx + sy)) <= 0):
                raise ValueError("Supply a positive scale for each observed cell")
            self.scales = sx + sy
        count = len(self.rows)
        self.chains = {(i, i + 1) for i in range(count - 1) if i + 1 != self.n}
        self.before = set(before)
        if any(not (0 <= a < count and 0 <= b < count) or a == b
               for a, b in self.before):
            raise ValueError("Invalid row comparison")
        self.hard = self.chains | self.before
        if len(_components(count, self.hard)) < count:
            raise ValueError("The requested order contains a cycle")
        self.cross, self.internal = [], []
        for a, b in combinations(range(count), 2):
            target = self.cross if a < self.n <= b else self.internal
            for j in range(self.m):
                target.append(Comparison(a, b, j, self.rows[b][j] - self.rows[a][j],
                                         self.scales[a][j], self.scales[b][j]))
        self.floor = max([Q(0)] + [-v.difference / (v.sx + v.sy) for v in self.internal])

    def _thresholds(self, e):
        # A forced Y_i -> X_k collides with X_t -> Y_s for t >= k, s <= i.
        a, b = self.lower, self.upper
        low = [[b + 1] * self.p for _ in range(self.n)]
        high = [[a - 1] * self.p for _ in range(self.n)]
        for k, y, _, d, sx, sy in self.cross:
            i = y - self.n
            margin = e * (sx + sy)
            low[k][i] = min(low[k][i], d + margin)
            high[k][i] = max(high[k][i], d - margin)
        for u, v in self.before:
            if u < self.n <= v:
                high[u][v - self.n] = b + 1
            if v < self.n <= u:
                low[v][u - self.n] = a - 1
        for k in reversed(range(self.n)):
            for i in range(self.p):
                if k + 1 < self.n:
                    high[k][i] = max(high[k][i], high[k + 1][i])
                if i:
                    high[k][i] = max(high[k][i], high[k][i - 1])
        for k in range(self.n):
            for i in reversed(range(self.p)):
                if k:
                    low[k][i] = min(low[k][i], low[k - 1][i])
                if i + 1 < self.p:
                    low[k][i] = min(low[k][i], low[k][i + 1])
        return low, high

    def _counts(self, x_first):
        lo, hi = x_first
        if (self.n != self.p or not isinstance(lo, int) or not isinstance(hi, int)
                or not 0 <= lo <= hi <= self.n):
            raise ValueError("Need equal lengths and integer counts 0 <= lo <= hi <= n")
        return lo, hi

    def weak_offsets(self, budget: Scalar, *, x_first=None) -> tuple[Interval, ...]:
        """All feasible clocks. Optionally bound the number of X_i before Y_i."""
        e = _q(budget)
        if e < 0:
            raise ValueError("Negative budget")
        if x_first is not None:
            lo, hi = self._counts(x_first)
        if e < self.floor:
            return ()
        low, high = self._thresholds(e)
        a, b = self.lower, self.upper
        if x_first is not None:
            if lo:
                b = min(b, sorted((low[i][i] for i in range(self.n)), reverse=True)[lo-1])
            if hi < self.n:
                a = max(a, sorted(high[i][i] for i in range(self.n))[self.n-hi-1])
        if a > b:
            return ()
        forbidden = ((low[k][i], high[k][i]) for k in range(self.n) for i in range(self.p))
        return _allowed(a, b, forbidden)

    def counted_witness(self, clock: Scalar, budget: Scalar, count: int) -> Witness | None:
        """Construct a weak-order witness with exactly count matched X rows first."""
        c, e = _q(clock), _q(budget)
        if not any(a <= c <= b for a, b in self.weak_offsets(e, x_first=(count, count))):
            return None
        low, high = self._thresholds(e)
        first = {i for i in range(self.n) if c < high[i][i]}
        for i in range(self.n):
            if len(first) < count and c <= low[i][i]:
                first.add(i)
        arcs = {(i, i+self.n) if i in first else (i+self.n, i) for i in range(self.n)}
        return self.witness(c, e, _extra=arcs)

    def cap(self) -> Q:
        """Clipping to each channel's observed range preserves all fixed cells."""
        caps = []
        for j in range(self.m):
            lo = min(r[j] - (self.upper if i >= self.n else 0)
                     for i, r in enumerate(self.rows))
            hi = max(r[j] - (self.lower if i >= self.n else 0)
                     for i, r in enumerate(self.rows))
            caps.append((hi - lo) / min(row[j] for row in self.scales))
        return max(caps)

    def candidates(self, cap: Q, *, sparse=False):
        """All potentially optimal radii up to a known feasible cap.

        For a fixed merge and editable set each cross constraint is a lower
        or upper affine bound on c. Only opposite slopes or domain contacts
        can set the first feasible radius.
        """
        a, b = self.lower, self.upper

        def rates(v):
            if sparse:
                return {Q(0), v.sx, v.sy, v.sx + v.sy}
            return (v.sx + v.sy,)

        values = {Q(0), cap}
        for v in self.internal:
            if v.difference < 0:
                for rate in rates(v):
                    if rate and -v.difference <= cap * rate:
                        values.add(-v.difference / rate)
        lower, upper = set(), set()
        for v in self.cross:
            d = v.difference
            for rate in rates(v):
                if d >= a and d - cap * rate <= b:
                    lower.add((d, rate))
                    if d > b:
                        values.add((d - b) / rate)
                if d <= b and d + cap * rate >= a:
                    upper.add((d, rate))
                    if d < a:
                        values.add((a - d) / rate)
        for d, s in lower:
            for f, w in upper:
                if d > f and d - f <= cap * (s + w):
                    values.add((d - f) / (s + w))
        return sorted(values)

    def optimal(self, *, x_first=None) -> Optimum:
        """Minimum weighted radius and all optimal clocks, with no time grid."""
        plain = optimize(self.rows[:self.n], self.rows[self.n:], self.lower, self.upper)
        smallest = min(map(min, self.scales))
        cap = plain.radius / smallest
        if not self.before and x_first is None:
            if smallest == max(map(max, self.scales)):
                return Optimum(plain.radius / smallest, plain.offsets)
        else:
            # The unrestricted solution need not respect extra comparisons.
            safe = self.cap()
            if not self.weak_offsets(safe, x_first=x_first):
                raise ValueError("No merge can meet the requested count and order")
            cap = min(cap, safe)
            while not self.weak_offsets(cap, x_first=x_first):
                cap = min(2 * cap, safe) if cap else safe
        values = self.candidates(cap)
        lo, hi = -1, len(values) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if self.weak_offsets(values[mid], x_first=x_first):
                hi = mid
            else:
                lo = mid
        return Optimum(values[hi], self.weak_offsets(values[hi], x_first=x_first))

    def witness(self, clock: Scalar, budget: Scalar, *, strict=False, distinct=False,
                editable: int | None = None, _extra=()) -> Witness | None:
        """Construct a repair or return None. Each series has distinct states.

        With strict maps, an X and a Y may share a state unless distinct=True.
        editable is a bit mask in row-major order. Unset cells stay fixed.
        """
        c, e = _q(clock), _q(budget)
        if not self.lower <= c <= self.upper or e < 0:
            raise ValueError("Invalid offset or budget")
        centers, lows, highs = [], [], []
        for i, (row, scales) in enumerate(zip(self.rows, self.scales)):
            center = tuple(z - (c if i >= self.n else 0) for z in row)
            widths = tuple(e * s if editable is None or editable & (1 << (i*self.m+j))
                           else Q(0) for j, s in enumerate(scales))
            centers.append(center)
            lows.append(tuple(z - w for z, w in zip(center, widths)))
            highs.append(tuple(z + w for z, w in zip(center, widths)))
        edges = self.hard.union(_extra)
        must_differ = self.chains.copy()
        count = len(self.rows)
        for i in range(count):
            for k in range(count):
                if i == k:
                    continue
                if any(x > y for x, y in zip(lows[i], highs[k])):
                    edges.add((k, i))
                    must_differ.add((k, i))
                elif strict and any(x == y for x, y in zip(lows[i], highs[k])):
                    edges.add((k, i))
        groups = _components(count, edges)
        rank = {v: j for j, group in enumerate(groups) for v in group}
        if len(groups) < count and (not strict or distinct or
                                    any(rank[i] == rank[k] for i, k in must_differ)):
            return None
        lo = [tuple(map(max, zip(*(lows[i] for i in g)))) for g in groups]
        hi = [tuple(map(min, zip(*(highs[i] for i in g)))) for g in groups]
        step = Q(0)
        if strict and len(groups) > 1:
            step = min((b - a) / (t - r) for r, t in combinations(range(len(groups)), 2)
                       for a, b in zip(lo[r], hi[t]))
            assert step > 0
        values = [lo[0]]
        for row in lo[1:]:
            values.append(tuple(max(x, y + step) for x, y in zip(row, values[-1])))
        fitted = tuple(values[rank[i]] for i in range(count))
        edits = tuple((i, j, x - z) for i, row in enumerate(fitted)
                      for j, (x, z) in enumerate(zip(row, centers[i])) if x != z)
        return Witness(c, groups, fitted, edits)

    def strict_offsets(self, budget: Scalar, *, distinct=False) -> tuple[Span, ...]:
        """All feasible clocks for strictly increasing channel maps."""
        e = _q(budget)
        result = []
        for a, b in self.weak_offsets(e):
            cuts = {a, b}
            for _, _, _, d, sx, sy in self.cross:
                for c in (d - e * (sx + sy), d + e * (sx + sy)):
                    if a < c < b:
                        cuts.add(c)
            points = sorted(cuts)
            pieces = [Span(c, c, True, True) for c in points]
            pieces += [Span(x, y, False, False) for x, y in zip(points, points[1:])]
            for span in sorted(pieces):
                if not self.witness((span.left + span.right) / 2, e, strict=True,
                                    distinct=distinct):
                    continue
                if (result and result[-1].right == span.left
                        and (span.left_closed or result[-1].right_closed)):
                    prev = result.pop()
                    span = Span(prev.left, span.right, prev.left_closed, span.right_closed)
                result.append(span)
        return tuple(result)

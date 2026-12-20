"""Exact minimax repair of ordered series. See PROOF.md for the model.

Use integers, decimal strings or Fractions. Row indices and series indices
start at zero. Offsets are subtracted before comparing the series.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction as Q

type Scalar = int | str | Q
type Rows = Sequence[Sequence[Scalar]]
type Matrix = tuple[tuple[Q, ...], ...]
type Interval = tuple[Q, Q]


@dataclass(frozen=True)
class Fit:
    radius: Q
    order: tuple[tuple[int, int], ...]  # (series, row) in merged order
    fitted: Matrix  # corrected rows in that order, with offsets subtracted


@dataclass(frozen=True)
class Optimum:
    radius: Q
    offsets: tuple[Interval, ...]  # all minimizers as disjoint closed intervals


def _q(value: Scalar) -> Q:
    if isinstance(value, float):
        raise TypeError("Use integers, Fractions or decimal strings instead of floats")
    return Q(value)


def _matrices(series: Sequence[Rows]) -> tuple[Matrix, ...]:
    data = tuple(tuple(tuple(map(_q, row)) for row in chain) for chain in series)
    if not data or any(not chain for chain in data):
        raise ValueError("Supply at least one row per series")
    m = len(data[0][0])
    if not m or any(len(row) != m for chain in data for row in chain):
        raise ValueError("All rows must have the same positive number of channels")
    return data


def _prefix_max(rows: Matrix) -> Matrix:
    result = [rows[0]]
    for row in rows[1:]:
        result.append(tuple(map(max, result[-1], row)))
    return tuple(result)


def _suffix_min(rows: Matrix) -> Matrix:
    result = [rows[-1]]
    for row in reversed(rows[:-1]):
        result.append(tuple(map(min, result[-1], row)))
    return tuple(reversed(result))


def _drop(first: Sequence[Q], last: Sequence[Q]) -> Q:
    return max(x - y for x, y in zip(first, last))


def merge(series: Sequence[Rows], offsets: Sequence[Scalar]) -> Fit:
    """Optimal weak order and witness for any number of fixed-offset series.

    Each series has a prescribed row order, even when observations are noisy.
    Minimize the maximum absolute change over all scalar entries.
    """
    data = _matrices(series)
    if len(offsets) != len(data):
        raise ValueError("Supply one fixed offset per series")
    chains = tuple(
        tuple(tuple(v - c for v in row) for row in chain)
        for chain, c in zip(data, map(_q, offsets))
    )
    suffixes = tuple(map(_suffix_min, chains))
    heads = {s: 0 for s in range(len(chains))}
    order = []
    worst = Q(0)
    while heads:
        # The cheapest possible first row of this remaining subproblem.
        remaining = [suffixes[s][i] for s, i in heads.items()]
        floor = tuple(map(min, zip(*remaining)))
        cost, s, i = min((_drop(chains[s][i], floor), s, i) for s, i in heads.items())
        worst = max(worst, cost)
        order.append((s, i))
        if i + 1 == len(chains[s]):
            del heads[s]
        else:
            heads[s] += 1

    radius = worst / 2
    rows = tuple(chains[s][i] for s, i in order)
    # Cap early values only when a later low value requires it. A running
    # maximum then gives a witness without moving every entry by the radius.
    capped = tuple(
        tuple(min(x, low + radius) for x, low in zip(row, floor))
        for row, floor in zip(rows, _suffix_min(rows))
    )
    return Fit(radius, tuple(order), _prefix_max(capped))


def _union(intervals: list[Interval]) -> tuple[Interval, ...]:
    result = []
    for left, right in sorted(intervals):
        if result and left <= result[-1][1]:
            result[-1] = (result[-1][0], max(right, result[-1][1]))
        else:
            result.append((left, right))
    return tuple(result)


def optimize(x: Rows, y: Rows, lower: Scalar, upper: Scalar) -> Optimum:
    """Minimize over all real c in [lower, upper] subtracted from Y only.

    No sampling of c. Return every optimum, including isolated points.
    Use merge([x, y], [0, c]) at any returned c for a corrected table.
    """
    a, b = _q(lower), _q(upper)
    if a > b:
        raise ValueError("The offset interval must be nonempty")
    x, y = _matrices([x, y])
    px, py = _prefix_max(x), _prefix_max(y)
    sx, sy = _suffix_min(x), _suffix_min(y)
    within = max(_drop(p, r) for p, r in zip(px + py, x + y))
    # X_k before Y_i costs at least c-L, Y_i before X_k at least H-c.
    pairs = sorted(
        (-_drop(xp, ys), _drop(yp, xs))
        for xp, xs in zip(px, sx)
        for yp, ys in zip(py, sy)
    )
    # Split by sorted L. The prefix constrains c from below via H, the
    # suffix from above via L. Clip absent constraints to the domain.
    left = a
    best = None
    intervals = []
    for k in range(len(pairs) + 1):
        right = pairs[k][0] if k < len(pairs) else b
        # t = 2e. Intersect [left-t, right+t] with [a,b].
        t = max(within, left - b, a - right, (left - right) / 2)
        if best is None or t < best:
            best = t
            intervals = []
        if t == best:
            intervals.append((max(a, left - t), min(b, right + t)))
        if k < len(pairs):
            left = max(left, pairs[k][1])
    return Optimum(best / 2, _union(intervals))

"""Exact pair and global budgets for fixed offsets (paper 2).

Input rows have already had their offsets subtracted. Scales are interval
half-widths at unit budget, not loss weights. All row indices start at zero.
"""

from collections.abc import Iterable
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations

from .order import Matrix, Rows, _matrices, _prefix_max


@dataclass(frozen=True)
class WeightedFit:
    pair: Q       # P
    radius: Q     # E
    spread: Q     # K
    order: tuple[int, ...]
    fitted: Matrix  # in output order


def fit_weighted(
    rows: Rows, scales: Rows, precedence: Iterable[tuple[int, int]] = ()
) -> WeightedFit:
    """Return P, E, K and a feasible table attaining E for a compatible DAG.

    With a fixed prefix, putting i first costs max D(i,j) over remaining j.
    Choose the cheapest available i. Moving i to the front of an optimal
    continuation respects precedence and adds only pairs costing at most
    the old optimum. Repeat on the suffix. This is the antimatroid greedy
    rule (Boyd and Faigle). Direct implementation: O(n²d + n³) arithmetic.
    """
    x, s = _matrices((rows, scales))
    n = len(x)
    if len(s) != n or any(v <= 0 for row in s for v in row):
        raise ValueError("Each cell requires a positive scale")
    pred = [set() for _ in x]
    for a, b in precedence:
        if not (0 <= a < n and 0 <= b < n):
            raise ValueError("Unknown row in precedence constraint")
        if any(v > w for v, w in zip(x[a], x[b])):
            raise ValueError("Precedence must respect the input coordinates")
        pred[b].add(a)

    def cost(i: int, j: int) -> Q:
        return max(
            max(Q(0), a - b) / (u + v)
            for a, b, u, v in zip(x[i], x[j], s[i], s[j])
        )

    d = [[cost(i, j) for j in range(n)] for i in range(n)]
    pair = max((min(d[i][j], d[j][i]) for i, j in combinations(range(n), 2)),
               default=Q(0))
    spread = max(max(col) / min(col) for col in zip(*s))
    left = set(range(n))
    order = []
    e = Q(0)
    while left:
        candidates = (
            (max(d[i][j] for j in left), i)
            for i in left if pred[i].isdisjoint(left)
        )
        best = min(candidates, default=None)
        if best is None:
            raise ValueError("Precedence graph contains a cycle")
        step, i = best
        e = max(e, step)
        order.append(i)
        left.remove(i)
    lower = tuple(tuple(a - e * b for a, b in zip(x[i], s[i])) for i in order)
    return WeightedFit(pair, e, spread, tuple(order), _prefix_max(lower))

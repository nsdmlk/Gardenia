"""Compare the short-path clauses to exhaustive tournaments and exact witnesses."""

from fractions import Fraction as Q
from itertools import combinations, product

import pytest

from theorem.cycle_search import UNITS
from theorem.five_sectors import witness
from theorem.short_paths import _instance, analyze


def brute_short(r, blocks):
    # Independent recursion: use <= 2 paid steps and any available free steps.
    u, hard, marked = _instance(blocks)
    fixed = hard.union(marked)
    free = [(i, j) for i, j in combinations(range(len(u)), 2)
            if (i, j) not in fixed and (j, i) not in fixed]
    best = 0
    for flips in product((1, -1), repeat=len(free)):
        edges = fixed | {arc[::d] for arc, d in zip(free, flips)}
        price = float("inf")
        for b, c in marked:
            s = [w if i in (b, c) else w * r for i, w in enumerate(u)]
            costs = [float("inf")] * len(u)
            costs[c] = 0
            for step in range(3):
                if step:
                    old = costs.copy()
                    for a, z in edges - hard:
                        costs[z] = min(costs[z], old[a] + s[a] + s[z])
                for a, z in hard:
                    costs[z] = min(costs[z], costs[a])
            if costs[b] != float("inf"):
                price = min(price, Q(costs[b], u[b] + u[c]))
        best = max(best, price)
    return best


@pytest.mark.parametrize("r,blocks", [
    (2, [(1,), (1,), (1,)]),
    (Q(3, 2), [(5, 1), (2, 3), (3,)]),
    (2, [(1,), (1, 1), (2, 1), (2,)]),
    (3, [(2, 3), (3, 1), (1, 2)]),
    (2, [(1, 1), (1, 1)]),
])
def test_brute_short(r, blocks):
    best = brute_short(r, blocks)
    assert analyze(r, best, blocks)[0] == "upper"
    status, price, tour = analyze(r, best - Q(1, 10**6), blocks)
    assert status != "upper" and price <= best
    u, hard, marked = _instance(blocks)
    assert hard.union(marked) <= tour
    assert len(tour) == len(u) * (len(u) - 1) // 2
    assert all((j, i) not in tour for i, j in tour)


@pytest.mark.parametrize("size,a,total,best", [
    (6, None, None, Q(3859267, 1146548)),
    (8, Q(122, 93), Q(258, 93), Q(17, 5)),
    (32, Q(166, 125), Q(281, 100), Q(148939, 43632)),
])
def test_sharp_for_fixed_weights_across_all_tournaments(size, a, total, best):
    if size == 6:
        blocks = list(zip(UNITS[::2], UNITS[1::2]))
    else:
        _, _, u, _, m = witness(size, 2, a, total)
        blocks = [tuple(u[m[i-1][1]:v+1]) for i, (v, _) in enumerate(m)]
    assert analyze(2, best, blocks) == ("upper", None, None)
    assert analyze(2, best - Q(1, 10**6), blocks)[:2] == ("witness", best)


def test_failed_long_path_is_not_a_lower_bound():
    blocks = [(6, 1), (5, 6), (7, 1), (1, 1), (1, 1), (1, 2)]
    status, price, _ = analyze(2, Q("2.7"), blocks)
    assert status == "unresolved" and price <= Q("2.7")
    with pytest.raises(ValueError):
        analyze(2, 3, [(1,), (1,)])
    with pytest.raises(ValueError):
        analyze(2, 3, [(0, 1), (1, 1)])

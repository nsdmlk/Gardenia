"""Independent tests for the common-threshold method, including open endpoints."""

from fractions import Fraction as Q
from itertools import combinations, product

import pytest

from theorem.ratio_bound import count_bound, obstruction_chain, split_bound


def brute(r, ratios):
    # Each entry denotes a linear function (a*T-b)/R.
    best = 2 * r
    for choices in product("AB", repeat=len(ratios)):
        out, inc = [(1, 1)], [(1, 1)]
        for v, choice in zip(ratios, choices):
            x, y = max(1, 1 / v), max(1, v)
            if choice == "A":
                out.append((y, r * x))
            else:
                inc.append((x, r * y))
        best = min(best, max((2 * r + b + d) / (a + c)
                             for a, b in out for c, d in inc))
    return best


@pytest.mark.parametrize("r", [Q(1), Q(3, 2), Q(2), Q(13)])
def test_all_assignments_and_obstruction(r):
    grid = list(map(Q, ("1/3", "3/4", "4/5", "1", "9/8", "5/4", "3")))
    for n in range(5):
        for items in combinations(grid, n):
            t, _ = split_bound(r, items)
            assert t == brute(r, items)
            assert split_bound(r, [1 / x for x in items])[0] == t
            assert not obstruction_chain(r, t, items)
            if t > r + 1:
                trial = t - min(Q(1, 10000), (t - r - 1) / 2)
                chain = obstruction_chain(r, trial, items)
                assert chain and list(chain) == sorted(set(chain), reverse=True)
                assert split_bound(r, chain)[0] > trial


@pytest.mark.parametrize("r", [Q(101, 100), Q(2), Q(3), Q(100)])
def test_worst_case_by_tangent_intervals(r):
    for d in range(1, 10):
        low, high = count_bound(r, d, bits=40)
        # Build the touching intervals at a rational approximation from below.
        h, k = (low - 1) / r, low / r
        z = h
        ratios = []
        for _ in range(d):
            x = max(1, (3 - z) / k)
            y = max(1, k * x + z - 2)
            assert k * x - y == 2 - z
            ratios.append(y / x)
            z = k * y - x
        assert z <= 2 - h
        assert len(set(ratios)) == d
        assert low <= split_bound(r, ratios)[0] <= high


def test_special_cases():
    assert split_bound(2, []) == (3, 0)
    assert split_bound(2, [1] * 10000 + [100]) == (Q(7, 2), 0)
    assert split_bound(2, ["3/4", "4/3"]) == (3, 1)
    assert split_bound(2, ["4/5", "5/4"]) == (Q(16, 5), 1)
    assert count_bound(2, 0) == (3, 3)
    assert count_bound(2, 1) == (Q(7, 2), Q(7, 2))
    assert count_bound(2, 2)[1] < Q("3.608496")
    assert obstruction_chain(2, 3, [1]) == (1,)
    assert not obstruction_chain(1, 2, [1])
    with pytest.raises(ValueError):
        split_bound(2, [0])
    with pytest.raises(ValueError):
        split_bound(0, [])
    with pytest.raises(ValueError):
        count_bound(2, -1)
    with pytest.raises(ValueError):
        obstruction_chain(2, 5, [1])

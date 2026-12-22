"""Exact checks for the three-block result, interval orders and counterexamples."""

from fractions import Fraction as Q
from itertools import combinations, permutations
from random import Random

import pytest

from theorem.cycle_search import (
    UNITS, audit, blocks, cycle, five_rows, free_pairs, six_blocks, six_tournament,
    subset_optimum,
)
from theorem.weighted import fit_weighted


def price(x, s, i, j):
    return max([Q(0)] + [Q(a-b, u+v) for a, b, u, v in zip(x[i], x[j], s[i], s[j])])


def brute(x, s, arcs):
    n = len(x)
    d = {(i, j): price(x, s, i, j) for i, j in permutations(range(n), 2)}
    return min(max(d[i, j] for i, j in combinations(order, 2))
               for order in permutations(range(n))
               if all(order.index(i) < order.index(j) for i, j in arcs))


def test_five_rows_symbolic_family():
    for r in (1, Q(101, 100), Q(3, 2), 2, 3, 10, 100):
        for i in range(11):
            t = 1 - Q(i*(r-1), 20*r)
            x, s, arcs = five_rows(r, t)
            f = fit_weighted(x, s, arcs)
            assert f.pair == 1
            assert f.radius == min((2*r+1+t)/(1+t), (r+1+2*r*t)/2)
            assert f.radius == brute(x, s, arcs)
            assert (f.radius > r+1) == (r > 1 and 0 < i < 10)
            assert 2*f.radius**2 + (r-3)*f.radius + 1-r-4*r*r <= 0
            for a, b in ((0, 1), (2, 0), (3, 0), (4, 0), (1, 2),
                         (1, 3), (4, 1), (2, 3), (2, 4), (3, 4)):
                assert price(x, s, a, b) <= 1


def test_minimal_example_and_subsets():
    x, s, arcs = five_rows(2, Q(5, 6))
    assert brute(x, s, arcs) == Q(19, 6)
    assert brute(x, s, []) <= 3
    for ids in combinations(range(5), 4):
        hard = [(ids.index(3), ids.index(4))] if 3 in ids and 4 in ids else []
        xx = [x[i] for i in ids]
        ss = [s[i] for i in ids]
        assert brute(xx, ss, hard) <= 3*fit_weighted(xx, ss, hard).pair
    # Distinct, strictly growing comparable rows still give a strict violation.
    x[4] = [v + Q(1, 100) for v in x[4]]
    f = fit_weighted(x, s, arcs)
    assert brute(x, s, arcs) == f.radius > 3*f.pair


def test_six_block_witness():
    assert len(free_pairs(3)) == 9
    assert len(free_pairs(4)) == 20
    x, s, arcs = six_blocks()
    assert all(u <= a <= 2*u for row, u in zip(s, UNITS) for a in row)
    tour = six_tournament()
    assert len(tour) == 66
    assert set(arcs + cycle(6)) <= tour
    assert all(price(x, s, a, b) <= 1 for a, b in tour)
    assert all(all(v <= w for v, w in zip(x[i], x[j])) for i, j in arcs)
    audit()


@pytest.mark.parametrize("r", [1, Q(3, 2), 2, 5, 100])
def test_three_blocks_and_interval_orders(r):
    rng = Random(221226)
    for _ in range(30):
        n = 6
        d = rng.randrange(3, 7)
        ends = [(i, i + rng.randrange(5)) for i in range(n)]
        interval_order = [(i, j) for i, j in combinations(range(n), 2)
                          if ends[i][1] < ends[j][0]]
        for arcs in (blocks(3), interval_order):
            x = [[rng.randrange(-8, 10) for _ in range(d)] for _ in range(n)]
            for i, j in arcs:
                x[j] = list(map(max, x[j], x[i]))
            u = [rng.randint(1, 20) for _ in range(n)]
            s = [[a*rng.choice([1, r]) for _ in range(d)] for a in u]
            f = fit_weighted(x, s, arcs)
            assert f.radius == subset_optimum(x, s, arcs)
            e, p = f.radius, f.pair
            if arcs == blocks(3):
                assert e <= (r+1)*p
            else:
                assert 2*e**2 + (r-3)*e*p + (1-r-4*r*r)*p**2 <= 0

"""Exact arithmetic and graph checks for the five-sector bound."""

from fractions import Fraction as Q
from itertools import combinations
from math import sqrt

import pytest

from theorem.five_sectors import cycle_price, limit, pattern, witness
from theorem.weighted import fit_weighted


def test_finite_certificate():
    x, s, units, hard, marked = witness(8, 2, Q(122, 93), Q(258, 93))
    assert (len(x), len(x[0])) == (85, 45)
    assert all(u <= v <= 2*u for row, u in zip(s, units) for v in row)
    fit = fit_weighted(x, s, hard)
    assert fit.pair == 1
    assert fit.radius == cycle_price(x, s, marked) == Q(17, 5)
    assert limit(2) == pytest.approx((21+sqrt(721))/14)


def test_long_cycle():
    x, s, _, _, marked = witness(32, 2, Q(166, 125), Q(281, 100))
    assert cycle_price(x, s, marked) == Q(148939, 43632)


@pytest.mark.parametrize("n", [1, 2, 5, 12])
def test_upper_bound_paths(n):
    hard, tour, marked = pattern(n)
    width = 2*n+1
    edges = set(tour)
    assert set(hard + marked) <= edges
    assert len(tour) == len(edges) == (5*width)*(5*width-1)//2
    assert all(((i, j) in edges) != ((j, i) in edges)
               for i, j in combinations(range(5*width), 2))

    def check(*path):
        assert len(set(path)) == len(path)
        assert (path[-1], path[0]) in marked
        assert set(zip(path, path[1:])) <= edges

    o, p, q, t, v = range(0, 5*width, width)
    last = 2*n
    check(1, p, t, o)
    check(p, q, v, last)
    check(1, 2, t, o)
    check(p, q, last-1, last)
    for j in range(1, last, 2):
        check(1, q+j, q+j+1, o)
        check(p, t+j, t+j+1, last)
        for i in range(1, last-1, 2):
            check(i+2, q+j, q+j+1, i, i+1)
    for i in range(1, last-1, 2):
        check(i+2, i+3, q, i, i+1)
        check(i+2, p, t, i, i+1)


@pytest.mark.parametrize("r,a,total", [
    (1, 1, 2), (Q(3, 2), Q(6, 5), Q(5, 2)),
    (2, Q(4, 3), Q(14, 5)), (12, Q(11, 6), 4), (100, Q(16, 9), 4),
])
def test_distances_without_rotation(r, a, total):
    """Bellman-Ford on each column checks the heap and the rotation shortcut."""
    n = 3
    x, s, units, hard, marked = witness(n, r, a, total)
    _, tour, _ = pattern(n)
    compulsory = set(hard)
    for z, (b, c) in enumerate(marked):
        w = [v if i in (b, c) else r*v for i, v in enumerate(units)]
        assert [row[z] for row in s] == w
        d = [float('inf')]*len(w)
        d[b] = 0
        for _ in range(len(w)-1):
            prev = d.copy()
            for i, j in tour:
                cost = 0 if (i, j) in compulsory else w[i]+w[j]
                d[i] = min(d[i], cost + prev[j])
            if prev == d:
                break
        assert [row[z] for row in x] == d
    assert cycle_price(x, s, marked) <= limit(float(r)) + 1e-12


@pytest.mark.parametrize("r", [1, 1.001, 1.2, 2, 3, 10, 11, 12, 100, 10000])
def test_both_branches(r):
    h = (limit(r)-1)/r
    k = h+1/r
    total = min(4, 2/(k-1))
    a = total/h-1
    assert (k-1)*total == pytest.approx((1+1/r)*a)
    assert 1-1e-12 <= a <= total/2+1e-12
    assert (total == 4) == (r >= 12)  # Only the sampled values.
    assert r+1 <= limit(r) <= (3*r+1+sqrt(17*r*r-2*r+1))/4


def test_general_ring_filters():
    """Check §6 independently on nonperiodic tournaments, including reversals."""
    from random import Random

    from theorem.five_sectors import _column

    rng = Random(20261222)
    for _ in range(200):
        blocks, units = [], []
        for _ in range(rng.randrange(3, 9)):
            i = len(units)
            units.extend(rng.randint(5, 12) for _ in range(rng.randint(1, 2)))
            blocks.append((i, len(units)-1))
        hard = {(i, j) for i, j in blocks if i != j}
        marked = [(b, c) for (_, b), (c, _) in zip(blocks, blocks[1:]+blocks[:1])]
        tour = hard.union(marked)
        for i, j in combinations(range(len(units)), 2):
            if (i, j) not in tour and (j, i) not in tour:
                tour.add((i, j) if rng.randrange(2) else (j, i))
        incoming = [[] for _ in units]
        for i, j in tour:
            incoming[j].append((i, (i, j) in hard))
        r = rng.choice([1, 2, 3, 12, 100])
        prices = []
        for b, c in marked:
            s = [u if i in (b, c) else r*u for i, u in enumerate(units)]
            prices.append(Q(_column(incoming, s, b)[c], units[b]+units[c]))
        w = min(prices)
        high = max(units[i]+units[j] for i, j in blocks)
        low = min(units[b]+units[c] for b, c in marked)
        assert w <= 1 + Q(r*high, low)
        check_obstruction(r, w, units, blocks)


def check_obstruction(r, w, units, blocks):
    # The proof of (2) applies at every threshold >= R+1 below W.
    if w <= r+1:
        return
    t = (w+r+1)/2
    k, h = t/r, (t-1)/r
    u = [Q(v, min(units)) for v in units]
    hard = {(i, j) for i, j in blocks if i != j}
    for start, end in blocks:
        for p in {start, end}:
            if u[p] == 1:
                oriented = hard if p == start else {(j, i) for i, j in hard}
                assert any(p not in (i, j) and k*u[j]-u[i] < h
                           and k*u[i]-u[j] < 2-h for i, j in oriented)


def test_obstruction_for_strict_witnesses():
    from theorem.cycle_search import UNITS, cycle, six_blocks

    x, s, hard = six_blocks()
    price = cycle_price(x, s, cycle(6))
    assert price > 3
    check_obstruction(2, price, UNITS, hard)
    x, s, units, hard, marked = witness(8, 2, Q(122, 93), Q(258, 93))
    price = cycle_price(x, s, marked)
    assert price > 3
    check_obstruction(2, price, units, hard+[(i, i) for i in range(0, len(units), 17)])

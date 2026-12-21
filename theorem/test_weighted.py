"""Small independent permutation oracles for the weighted common-order bounds."""

from fractions import Fraction as Q
from itertools import combinations, permutations
from random import Random

import pytest

from theorem.weighted import fit_weighted


def check_against_orders(x, s, arcs=()):
    """Optimize each linear extension separately, without greedy choices."""
    fit = fit_weighted(x, s, arcs)
    rows = range(len(x))
    costs = {
        (i, j): max(Q(0), *(Q(x[i][h] - x[j][h], s[i][h] + s[j][h])
                            for h in range(len(x[0]))))
        for i, j in permutations(rows, 2)
    }
    orders = [p for p in permutations(rows) if all(p.index(i) < p.index(j) for i, j in arcs)]
    assert fit.order in orders
    assert fit.radius == min(max((costs[a] for a in combinations(p, 2)), default=0)
                             for p in orders)
    assert fit.pair == max((min(costs[i, j], costs[j, i]) for i, j in combinations(rows, 2)),
                           default=0)
    assert fit.pair <= fit.radius <= (fit.spread + 1) * fit.pair
    for i, corrected in zip(fit.order, fit.fitted, strict=True):
        for y, a, b in zip(corrected, x[i], s[i], strict=True):
            assert abs(y - a) <= fit.radius * b
    assert all(list(col) == sorted(col) for col in zip(*fit.fitted))
    return fit


TWO = ((0, 1), (2, 3))


def test_near_separable_sharp_supremum():
    # 30 x 52 parameter pairs, 6 linear extensions each.
    x = [[0, 1], [0, 1], [1, 0], [1, 0]]
    for r in [Q(i, 3) for i in range(3, 32)] + [Q(1000)]:
        for n in [*range(1, 51), 1000, 10**6]:
            t = Q(1, n)
            s = [[r, 1], [1, r], [t, r*t], [r*t, t]]
            f = check_against_orders(x, s, TWO)
            assert f.pair == 1 / (r + t)
            assert f.radius == 1 / (1 + t)
            assert r * f.pair - f.radius == (r - 1)*t / ((r + t)*(1 + t))


@pytest.mark.parametrize("k", [1, Q(5, 3), 3, 10**6])
def test_exact_extrema(k):
    h = k + 1
    x = [[0, 2*h, h], [h, 0, 2*h], [2*h, h, 0]]
    f = check_against_orders(x, [[1, 1, k], [k, 1, 1], [1, k, 1]])
    assert (f.spread, f.pair, f.radius) == (k, 1, h)
    x = [[0, h], [0, h], [h, 0], [h, 0]]
    s = [[k, 1], [1, k], [1, k], [k, 1]]
    f = check_against_orders(x, s, TWO)
    assert (f.spread, f.pair, f.radius) == (k, 1, Q(h, 2))
    assert check_against_orders(x, s).radius == 1
    if k == 3:
        for ids in combinations(range(4), 3):
            arcs = [(ids.index(i), ids.index(j)) for i, j in TWO if i in ids and j in ids]
            sub = check_against_orders([x[i] for i in ids], [s[i] for i in ids], arcs)
            assert sub.radius == 1


def check_dag_bound(fit, r):
    # The positive root in paper2/DAG_BOUND.md, with no rounded radicals.
    p, e = fit.pair, fit.radius
    assert 2*e**2 - (3*r+1)*e*p - r*(r-1)*p**2 <= 0


def test_compatible_dags_and_separable_scales():
    rng = Random(121221)
    for _ in range(60):
        n, d = rng.randrange(3, 7), rng.randrange(2, 5)
        x = [[rng.randrange(-8, 9) for _ in range(d)] for _ in range(n)]
        arcs = []
        for i, j in combinations(range(n), 2):
            if rng.randrange(4) == 0:
                arcs.append((i, j))
                x[j] = list(map(max, x[i], x[j]))
        u = [rng.randrange(1, 30) for _ in range(n)]
        v = [rng.randrange(1, 10) for _ in range(d)]
        for r in (1, 4):
            s = [[a*b*rng.randint(1, r) for b in v] for a in u]
            f = check_against_orders(x, s, arcs)
            check_dag_bound(f, r)
            g = check_against_orders(x, s)
            assert g.radius <= (r+1)*g.pair
            if d == 2:
                assert g.radius == g.pair


def test_block_scale_transitions():
    # Include large changes of scale inside blocks, and the reversed problem.
    rng = Random(21062026)
    arcs = [(0, 1), (2, 3), (4, 5)]
    for r in (1, Q(11, 10), Q(5, 3), 2, 3, 10):
        for _ in range(50):
            x = []
            for _ in arcs:
                first = [rng.randrange(-10, 11) for _ in range(3)]
                x.extend([first, [a + rng.randrange(3) for a in first]])
            u = [rng.choice((1, 2, 5, 100)) for _ in x]
            s = [[a * rng.choice((1, r)) for _ in range(3)] for a in u]
            f = check_against_orders(x, s, arcs)
            check_dag_bound(f, r)
            rev = check_against_orders([[-v for v in row] for row in x], s,
                                       [(j, i) for i, j in arcs])
            assert (rev.radius, rev.pair) == (f.radius, f.pair)


def test_zero_touch_and_invalid_inputs():
    assert check_against_orders([[2]], [[1]]).radius == 0
    assert check_against_orders([[1], [1], [3]], [[3], [2], [1]], [(0, 1)]).pair == 0
    assert fit_weighted([[0, 2], [2, 0]], [[1, 1]]*2).fitted == ((-1, 1), (1, 1))
    with pytest.raises(ValueError, match="cycle"):
        fit_weighted([[0], [0]], [[1], [1]], [(0, 1), (1, 0)])
    with pytest.raises(ValueError, match="respect"):
        fit_weighted([[2], [1]], [[1], [1]], [(0, 1)])
    with pytest.raises(ValueError, match="Unknown"):
        fit_weighted([[0]], [[1]], [(-1, 0)])
    for s in ([[0]], [[-1]], [[1], [2]], [[1, 2]]):
        with pytest.raises(ValueError):
            fit_weighted([[1]], s)
    with pytest.raises(TypeError):
        fit_weighted([[0]], [[0.1]])

"""Exercise both sides of the algebraic equalities and the Galois certificate."""

from fractions import Fraction as Q
import json

import pytest

from theorem.gamma_exact import (
    DATA, ROOTS, WITNESSES, Root, check_factors, evaluate, example_price,
    lower, tournament, upper,
)


@pytest.mark.parametrize("m,counts", [(4, (34, 0)), (5, (491, 3)), (6, (1367, 2))])
def test_all_orientations(m, counts):
    assert upper(m) == counts


def test_reject_corrupted_trees():
    tree = json.loads((DATA / "gmt5.json").read_text())
    with pytest.raises(ValueError, match="repeated split"):
        upper(5, [tree[0]] + tree)
    with pytest.raises(ValueError, match="unproved"):
        upper(5, [[0]])
    with pytest.raises(ValueError, match="incomplete tree"):
        upper(5, tree + [1])


def test_modular_certificates():
    check_factors()
    assert ROOTS[6][0] == (-32, -76, -45, 9, 26, 18)


@pytest.mark.parametrize("m", [5, 6])
def test_weights_against_explicit_formulas(m):
    root = Root(m)
    t = root.lo
    assert evaluate(root.p, t) < 0 < evaluate(root.p, root.hi)
    if m == 5:
        a = (2*t*t+1)/(2+3*t)
        d = 2/t-a
    else:
        a = (2*t**3+7*t*t-4)/(8+8*t-t*t)
        d = t*(a+2*t-1)/4
    b = (2*d+2*t-t*a)/(t+1)
    weights = [a, a, b, 2*t-b, 1, 1, 1, 2*t-2*a, d, d]
    if m == 6:
        i = (2+b+2*d-t*d)/(1+t)
        weights += [i, 2*d+b-i]
    u = [evaluate(v, t) for v in lower(m)]
    assert all(abs(v/u[4]-w) < Q(1, 10**20) for v, w in zip(u, weights, strict=True))

    # Independent rational Floyd-Warshall check near the algebraic root.
    n = 2*m
    tour = tournament(WITNESSES[m][0], n)
    for tail in range(1, n, 2):
        head = (tail+1) % n
        s = weights.copy()
        s[tail] = s[head] = 0
        cost = [[0 if i == j else 3*sum(s) for j in range(n)] for i in range(n)]
        for i, j in tour:
            cost[i][j] = 0 if i % 2 == 0 and j == i+1 else s[i]+s[j]
        for k in range(n):
            for i in range(n):
                for j in range(n):
                    cost[i][j] = min(cost[i][j], cost[i][k]+cost[k][j])
        ratio = cost[head][tail]/(weights[head]+weights[tail])
        assert abs(ratio-t) < Q(1, 10**20)


def test_larger_witnesses():
    assert example_price(7) == Q(196245209, 137005093)
    assert example_price(8) == Q(356189748, 248649901)

"""Checks of the determinant criterion and the finite five-sector formula."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from random import Random

import pytest

from theorem.five_sectors import pattern
from theorem.gamma_m import (
    _det, bracket, exceeds, path_rows, residual, sector_price, sector_weights,
)


def test_determinants_with_pivoting():
    rng = Random(123)
    for n in range(1, 6):
        for _ in range(20):
            a = [[rng.randrange(-2, 3) for _ in range(n)] for _ in range(n)]
            expected = 0
            for p in permutations(range(n)):
                term = (-1)**sum(p[i] > p[j] for i, j in combinations(range(n), 2))
                for i, j in enumerate(p):
                    term *= a[i][j]
                expected += term
            assert _det(a) == expected


def test_strict_signs_and_degeneracies():
    # Three singletons. Summing all three path inequalities gives t < 1.
    marked = [(0, 1), (1, 2), (2, 0)]
    rows = path_rows(3, [], marked, marked)
    assert len(rows) == 3
    assert exceeds(rows*2, Q(999, 1000))  # all-zero cofactor lists may occur
    assert not exceeds(rows, 1)
    assert not exceeds(rows, Q(1001, 1000))
    # An unattained optimum: u1/(u1+u2) tends to 1 as u2 tends to 0.
    assert exceeds([((1, 0), (1, 1))], Q(99, 100))
    assert not exceeds([((1, 0), (1, 1))], 1)
    assert not exceeds([((0, 0), (1, 1))], 0)


def test_two_pairs_all_tournaments():
    hard = [(0, 1), (2, 3)]
    marked = [(1, 2), (3, 0)]
    for a, b in product([(0, 2), (2, 0)], [(1, 3), (3, 1)]):
        rows = path_rows(4, hard, hard+marked+[a, b], marked)
        assert ((1, 0, 0, 1), (0, 1, 1, 0)) in rows
        assert ((0, 1, 1, 0), (1, 0, 0, 1)) in rows
        # Parallel chords constrain both parts of the same denominator.
        # Their optimal value is 1/sqrt(2). Opposite chords give supremum 1.
        if (a[0] < a[1]) == (b[0] < b[1]):
            assert exceeds(rows, Q(7071, 10000))
            assert not exceeds(rows, Q(7072, 10000))
        else:
            assert exceeds(rows, Q(99, 100))
        assert not exceeds(rows, 1)


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5, 6, 7, 8, 12, 15, 16, 32])
def test_geometric_profile_on_original_graph(n):
    lo, hi = bracket(n)
    assert residual(n, lo) >= 0 >= residual(n, hi)
    assert hi-lo < Q(1, 2**48)
    weights = sector_weights(n, lo)
    assert len(weights) == 2*n+1
    assert weights[1:] == weights[:0:-1]
    assert min(weights) == weights[0] > 0
    assert lo <= sector_price(weights) <= hi
    if n > 1:
        assert bracket(n-1)[1] < lo
        with pytest.raises(ValueError):
            sector_weights(n, hi)


def test_first_roots():
    assert bracket(1) == (Q(4, 3),)*2
    for n, poly in [(2, lambda x: 5*x*x-4*x-4), (3, lambda x: 7*x*x-7*x-4)]:
        lo, hi = bracket(n)
        assert poly(lo) < 0 < poly(hi)


@pytest.mark.parametrize("n", [2, 3, 6])
def test_return_paths_for_the_second_single_shift(n):
    hard, tour, marked = pattern(n)
    edges = set(tour)
    w = 2*n+1
    for i in range(1, n):
        for mid in [[3*w, 0]] + [[3*w+2*j-1, 3*w+2*j] for j in range(1, n+1)]:
            path = [2*i+1, 2*i+2, *mid, 2*i]
            assert (path[0], path[1]) in hard
            assert (path[-1], path[0]) in marked
            assert set(zip(path, path[1:])) <= edges


@pytest.mark.parametrize("n", [1, 2, 3, 4, 5])
def test_independent_full_graph_lp(n):
    """Independent numerical cross-check. No symmetry, equal totals or path list."""
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    hard, tour, marked = pattern(n)
    hard = set(hard)
    size = 5*(2*n+1)
    # Free vertex potentials in each column certify all shortest-path bounds.
    # Set each target to zero. A common positive weight floor excludes zero rows.
    def feasible(t):
        row, col, val = [], [], []
        bounds = [(1, None)]*size
        count = 0
        for b, c in marked:
            offset = len(bounds)
            bounds.extend([(None, None)]*size)
            bounds[offset+b] = (0, 0)
            for i, j in tour:
                entries = [(offset+i, 1), (offset+j, -1)]
                if (i, j) not in hard:
                    entries.extend((v, -1) for v in (i, j) if v not in (b, c))
                for index, coeff in entries:
                    row.append(count)
                    col.append(index)
                    val.append(coeff)
                count += 1
            row.extend([count]*3)
            col.extend([b, c, offset+c])
            val.extend([t, t, -1])
            count += 1
        matrix = coo_matrix((val, (row, col)), shape=(count, len(bounds)))
        result = linprog([1]*size+[0]*(len(bounds)-size), A_ub=matrix,
                         b_ub=[0]*count, bounds=bounds, method="highs")
        assert result.status in (0, 2), result.message
        return result.success

    x = float(bracket(n)[0])
    assert feasible(x-1e-5)
    assert not feasible(x+1e-5)

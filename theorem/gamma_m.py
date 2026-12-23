"""Exact rational checks for the two formulas in paper2/GAMMA_M.md.

The determinant test is intentionally for tiny tournaments. The five-sector
calculation uses a scalar equation and verifies weights on the original graph.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import lcm

from .five_sectors import _column, pattern


def path_rows(n, hard, tour, marked):
    """Distinct pairs (A, B) for simple return paths, with endpoint costs zero."""
    hard = set(hard)
    out = [[] for _ in range(n)]
    for i, j in tour:
        out[i].append(j)
    rows = set()
    for b, c in marked:
        denom = tuple(int(i in (b, c)) for i in range(n))
        counts = [0]*n

        def visit(i, seen):
            if i == b:
                rows.add((tuple(counts), denom))
                return
            for j in out[i]:
                if j in seen:
                    continue
                paid = (i, j) not in hard
                counts[i] += paid and i != c
                counts[j] += paid and j != b
                visit(j, seen | {j})
                counts[i] -= paid and i != c
                counts[j] -= paid and j != b

        visit(c, {c})
    return sorted(rows)


def _det(rows):
    """Integer determinant by fraction-free elimination."""
    a = [list(row) for row in rows]
    sign = prev = 1
    for k in range(len(a)-1):
        if not a[k][k]:
            pivot = next((i for i in range(k+1, len(a)) if a[i][k]), None)
            if pivot is None:
                return 0
            a[k], a[pivot] = a[pivot], a[k]
            sign *= -1
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                a[i][j] = (a[i][j]*a[k][k] - a[i][k]*a[k][j]) // prev
        prev = a[k][k]
    return sign*a[-1][-1]


def exceeds(rows, threshold):
    """Is the supremum for one skeleton STRICTLY above a rational threshold?"""
    t = Q(threshold)
    n = len(rows[0][0])
    h = [tuple(t.denominator*x - t.numerator*y for x, y in zip(a, b, strict=True))
         for a, b in rows]
    h.extend(tuple(int(i == j) for i in range(n)) for j in range(n))

    @cache
    def minor(ids):
        return _det([h[i] for i in ids])

    for group in combinations(range(len(h)), n+1):
        signs = set()
        for j in range(n+1):
            z = (-1)**j * minor(group[:j] + group[j+1:])
            if z:
                signs.add(z > 0)
            if len(signs) == 2:
                break
        if len(signs) == 1:
            return False
    return True


def _shape(n):
    if n < 1:
        raise ValueError("At least one pair per sector is required")
    r = max(0, (n-2)//2)
    return r, n-1-2*r


def residual(n, t):
    """Nonnegative iff t <= lambda_n for 4/3 <= t <= 3/2."""
    t = Q(t)
    r, ell = _shape(n)
    return ((1+1/t)**r * (1/t + Q(3, 4) - t)
            - (Q(3, 2)-t) * (1-ell/(2*(t+1))))


def bracket(n, bits=48):
    """Enclose the exact root with rationals, without a floating-point solver."""
    _shape(n)
    if n == 1:
        return Q(4, 3), Q(4, 3)
    lo, hi = Q(4, 3), Q(3, 2)
    for _ in range(bits):
        mid = (lo+hi)/2
        if residual(n, mid) >= 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def sector_weights(n, t):
    """One sector, scaled to integers, certifying a rational lower bound."""
    t = Q(t)
    r, ell = _shape(n)
    if not Q(4, 3) <= t <= Q(3, 2) or residual(n, t) < 0:
        raise ValueError("Threshold outside the certified range")
    step = (Q(3, 2)-t)/(t+1)
    left = [(Q(1, 2)-ell*step/2-(t-1))/(1+1/t)**j + t-1
            for j in range(r, -1, -1)]
    f = left + [left[-1]+j*step for j in range(1, ell+1)]
    f.extend(1-x for x in reversed(left[:-1]))
    weights = [Q(1)]
    for x in f:
        weights.extend((4*x, 4*(1-x)))
    factor = lcm(*(x.denominator for x in weights))
    return [int(x*factor) for x in weights]


def sector_price(weights):
    """Minimum path ratio at t=1/R=0. Use rotation only to skip equal columns."""
    n = (len(weights)-1)//2
    hard, tour, marked = pattern(n)
    hard = set(hard)
    units = list(weights)*5
    incoming = [[] for _ in units]
    for i, j in tour:
        incoming[j].append((i, (i, j) in hard))
    prices = []
    for b, c in marked[:n+1]:
        s = units.copy()
        s[b] = s[c] = 0
        prices.append(Q(_column(incoming, s, b)[c], units[b]+units[c]))
    return min(prices)


if __name__ == "__main__":
    for n in (1, 2, 3, 4, 5, 8, 16, 32, 64):
        lo, hi = bracket(n)
        price = sector_price(sector_weights(n, lo))
        if not lo <= price <= hi:
            raise AssertionError((n, lo, price, hi))
        print(f"n={n:2d}  blocks={5*(n+1):3d}  lambda={float(price):.12f}")

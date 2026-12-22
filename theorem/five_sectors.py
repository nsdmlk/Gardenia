"""Five-sector cycle witnesses for the common-order problem.

All certificates use integers or fractions. Only the display of the limiting
bound uses square roots. See paper2/FIVE_SECTORS.md for the two proofs.
"""

from fractions import Fraction as Q
from heapq import heappop, heappush
from math import lcm, sqrt

from .weighted import fit_weighted


def limit(r):
    """Supremum of the marked-cycle price in this family, not the general C*."""
    if r < 1:
        raise ValueError("R must be at least one")
    q = 1 - 1 / r
    g = 2 - q
    h1 = (q + sqrt(q*q + 8*g/(g+2))) / 2
    h2 = (4*q - g + sqrt((g-4*q)**2 + 64*g)) / 8
    return 1 + r * min(h1, h2)


def pattern(n):
    """Return mandatory arcs, the cheap tournament and marked numerical arcs."""
    if n < 1:
        raise ValueError("Each sector needs at least one two-row block")
    width = 2*n + 1
    ranks, hard, blocks = [], [], []
    for sector in range(5):
        base = sector * width
        ranks.append(sector)
        blocks.append((base, base))
        for j in range(n):
            a = base + 2*j + 1
            ranks.extend((sector-1, sector+1))
            hard.append((a, a+1))
            blocks.append((a, a+1))
    # Chronological i < j. The reverse lift has rank difference 5 - delta.
    tour = [(i, j) if ranks[j]-ranks[i] <= 2 else (j, i)
            for j in range(len(ranks)) for i in range(j)]
    marked = [(b, c) for (_, b), (c, _) in zip(blocks, blocks[1:] + blocks[:1])]
    return hard, tour, marked


def _column(incoming, s, b):
    """Shortest distances to b. Mandatory arcs really have length zero."""
    dist = [None]*len(s)
    dist[b] = 0
    queue = [(0, b)]
    while queue:
        v, j = heappop(queue)
        if dist[j] != v:
            continue
        for i, mandatory in incoming[j]:
            candidate = v if mandatory else v + s[i] + s[j]
            if dist[i] is None or candidate < dist[i]:
                dist[i] = candidate
                heappush(queue, (candidate, i))
    if None in dist:
        raise ValueError("The prescribed cycle must visit every row")
    return dist


def witness(n, r, a, total):
    """Integer tables X, S, row units, hard arcs and one marked arc per column.

    Each sector starts with a singleton of unit weight. The first weights of
    the n pairs interpolate from a to total-a. Scale all units simultaneously
    to clear rational denominators. Use rotational symmetry only for columns.
    """
    r, a, total = map(Q, (r, a, total))
    if n < 2 or r < 1 or not 1 <= a <= total/2:
        raise ValueError("Require n >= 2, R >= 1 and 1 <= a <= total/2")
    step = (total-2*a)/(n-1)
    base = [Q(1)]
    for j in range(n):
        first = a + j*step
        base.extend((first, total-first))
    scale = r.denominator * lcm(*(v.denominator for v in base))
    units = [int(v*scale) for v in base]*5
    large = [int(v*r) for v in units]
    hard, tour, marked = pattern(n)
    compulsory = set(hard)
    incoming = [[] for _ in units]
    for i, j in tour:
        incoming[j].append((i, (i, j) in compulsory))
    cols = []
    for b, c in marked[:n+1]:
        s = large.copy()
        s[b], s[c] = units[b], units[c]
        cols.append((_column(incoming, s, b), s))
    x, scales = [[] for _ in units], [[] for _ in units]
    for sector in range(5):
        shift = sector*len(base)
        for dist, s in cols:
            for i in range(len(units)):
                x[i].append(dist[i-shift])
                scales[i].append(s[i-shift])
    return x, scales, units, hard, marked


def cycle_price(x, s, marked):
    """Lower bound from each arc's own column, without optimizing the order."""
    return min(Q(x[c][j]-x[b][j], s[b][j]+s[c][j])
               for j, (b, c) in enumerate(marked))


def audit():
    for n, a, total in [(8, Q(122, 93), Q(258, 93)), (32, Q(166, 125), Q(281, 100))]:
        x, s, units, hard, marked = witness(n, 2, a, total)
        price = cycle_price(x, s, marked)
        # The first sector suffices here because all other columns are rotations.
        _, tour, _ = pattern(n)
        if not all(u <= v <= 2*u for row, u in zip(s, units) for v in row):
            raise AssertionError("Bad scale")
        for j in range(n+1):
            if any(x[i][j] > x[k][j] for i, k in hard):
                raise AssertionError("Mandatory comparison failed")
            if any(x[i][j] - x[k][j] > s[i][j] + s[k][j] for i, k in tour):
                raise AssertionError("Cheap direction failed")
        print(f"{len(x)} x {len(marked)}: P <= 1, E >= {price} ({float(price):.9f})")
        if n == 8:
            fit = fit_weighted(x, s, hard)
            if (fit.pair, fit.radius) != (1, Q(17, 5)):
                raise AssertionError("Unexpected exact optimum")
            print(f"Independent fit: P = {fit.pair}, E = {fit.radius}")
    print(f"Five-sector limit at R=2: {limit(2):.12f}")


if __name__ == "__main__":
    audit()

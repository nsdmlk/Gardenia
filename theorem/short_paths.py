"""Two-paid-edge clauses for fixed rings. See paper2/SHORT_PATHS.md."""

from fractions import Fraction as Q
from itertools import combinations
from math import lcm

from theorem.five_sectors import _column


def _instance(blocks):
    units, ends = [], []
    for block in blocks:
        weights = tuple(map(Q, block))
        if len(weights) not in (1, 2) or min(weights) <= 0:
            raise ValueError("Use (u,) for a singleton or (x,y) for a pair")
        a = len(units)
        units.extend(weights)
        ends.append((a, len(units) - 1))
    if len(ends) < 2 or len(units) < 3:
        raise ValueError("Need a ring with at least two blocks and three rows")
    scale = lcm(*(u.denominator for u in units))
    u = [int(x * scale) for x in units]
    hard = {(a, b) for a, b in ends if a != b}
    marked = [(v[1], w[0]) for v, w in zip(ends, ends[1:] + ends[:1])]
    return u, hard, marked


def _solve(graph, reverse):
    """Kosaraju on implications. Negation toggles bit zero."""
    seen, order = set(), []
    for root in range(len(graph)):
        if root in seen:
            continue
        stack = [(root, False)]
        while stack:
            node, done = stack.pop()
            if done:
                order.append(node)
            elif node not in seen:
                seen.add(node)
                stack.append((node, True))
                stack.extend((v, False) for v in graph[node] if v not in seen)
    comp = [-1] * len(graph)
    for rank, root in enumerate(reversed(order)):
        if comp[root] != -1:
            continue
        comp[root] = rank
        stack = [root]
        while stack:
            for v in reverse[stack.pop()]:
                if comp[v] == -1:
                    comp[v] = rank
                    stack.append(v)
    if any(comp[i] == comp[i ^ 1] for i in range(0, len(graph), 2)):
        return None
    return comp


def analyze(r, t, blocks):
    """Return (status, W, orientation). 'upper' proves W<=T for all tournaments.

    'witness' proves W>T by exact distances. 'unresolved' means that the chosen
    orientation passed the two-edge test but failed the full shortest-path test.
    Only a singleton has a one-entry block. Equal two-entry blocks are pairs.
    """
    r, t = Q(r), Q(t)
    if r < 1 or t < 1:
        raise ValueError("Need R >= 1 and threshold >= 1")
    u, hard, marked = _instance(blocks)
    n = len(u)
    pairs = list(combinations(range(n), 2))
    var = {}
    for i, (a, b) in enumerate(pairs):
        var[a, b], var[b, a] = 2*i, 2*i+1
    graph = [[] for _ in var]
    reverse = [[] for _ in var]

    def imply(a, b):
        graph[a].append(b)
        reverse[b].append(a)

    for edge in hard.union(marked):
        v = var[edge]
        imply(v ^ 1, v)
    following = dict(hard)
    preceding = {b: a for a, b in hard}
    middle = [(i, i) for i in range(n)] + sorted(hard)
    rn, rd = r.numerator, r.denominator
    for b, c in marked:
        weights = [rn * x for x in u]
        weights[b], weights[c] = rd * u[b], rd * u[c]
        budget = t.numerator * (u[b] + u[c]) * rd // t.denominator
        heads = [c, following[c]] if c in following else [c]
        tails = [b, preceding[b]] if b in preceding else [b]
        for w in heads:
            for v in tails:
                left = budget - weights[w] - weights[v]
                if left < 0:
                    continue
                # Endpoints belong to different blocks. Paid edges may be
                # overcharged if mandatory, which cannot create a false ban.
                direct = var[w, v]
                imply(direct, direct ^ 1)
                for a, z in middle:
                    if weights[a] + weights[z] > left or w == a or z == v:
                        continue
                    # A repeated row gives a walk. Erasing loops only lowers
                    # its cost. Every simple path is included as well.
                    first, second = var[w, a], var[z, v]
                    imply(first, second ^ 1)
                    imply(second, first ^ 1)
    comp = _solve(graph, reverse)
    if comp is None:
        return "upper", None, None
    tour = {(i, j) for (i, j), v in var.items() if comp[v] > comp[v ^ 1]}
    incoming = [[] for _ in u]
    for a, b in tour:
        incoming[b].append((a, (a, b) in hard))
    prices = []
    for b, c in marked:
        weights = [rn * x for x in u]
        weights[b], weights[c] = rd * u[b], rd * u[c]
        prices.append(Q(_column(incoming, weights, b)[c], rd * (u[b] + u[c])))
    price = min(prices)
    return ("witness" if price > t else "unresolved"), price, tour

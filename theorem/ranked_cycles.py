"""Exact certificates for repeated rings with arbitrary integer ranks.

A period is a list of tuples (rank,) and (rank_A, rank_B). Ranks increase by
one on going to the next period. See paper2/RANKED_CYCLES.md.
"""
from fractions import Fraction as Q


def compare_h(r, x):
    """Sign of min(h1,h2) - x, using rational arithmetic only."""
    r, x = Q(r), Q(x)
    if r < 1:
        raise ValueError("R must be at least one")
    if x < 1:
        return 1
    q = 1 - 1/r
    g = 2 - q
    p = max((g+2)*x*(x-q)-2*g, 4*x*(x-q)+g*x-4*g)
    return (p < 0) - (p > 0)


def _layout(period, copies):
    if not period or any(len(block) not in (1, 2) for block in period):
        raise ValueError("A nonempty period of singletons and pairs is required")
    if copies < 3 or copies % 2 == 0:
        raise ValueError("Require an odd number of copies >= 3")
    ranks, blocks = [], []
    for offset in range(copies):
        for block in period:
            first = len(ranks)
            ranks.extend(value+offset for value in block)
            blocks.append((first, len(ranks)-1))
    if any(not isinstance(rank, int) for rank in ranks):
        raise ValueError("Use integer ranks")
    ell = copies//2
    if any(b-a > ell for a, b in zip(ranks, ranks[1:]+[ranks[0]+copies])):
        raise ValueError("A ring edge is missing")
    hard = [(i, j) for i, j in blocks if i != j]
    marked = [(b, c) for (_, b), (c, _) in zip(blocks, blocks[1:]+blocks[:1])]
    return ranks, hard, marked


def pattern(period, copies):
    """Materialize the tournament for independent checks on small rings."""
    ranks, hard, marked = _layout(period, copies)
    tour = [(i, j) if ranks[j]-ranks[i] <= copies//2 else (j, i)
            for j in range(len(ranks)) for i in range(j)]
    return hard, tour, marked


def certificate(period, copies, units, r):
    """Return a marked edge and a reverse path of price at most B5(R).

    Select the path on averaged weights, then choose a rotation that works
    with the actual weights. No shortest-path solver or floating-point test.
    """
    ranks, hard, marked = _layout(period, copies)
    r = Q(r)
    units = list(map(Q, units))
    width = sum(map(len, period))
    n = copies*width
    if len(units) != n or min(units) <= 0 or r < 1:
        raise ValueError("Require positive units for every row and R >= 1")
    mean = [sum(units[i::width])/copies for i in range(width)]
    minimum = min(mean)
    p = next((i for _, i in marked if i < width and mean[i] == minimum), None)
    # Reverse both the order of the rows and their ranks when p ends a pair.
    if p is None:
        reverse = [tuple(-x for x in reversed(block)) for block in reversed(period)]
        (b, c), path = certificate(reverse, copies, units[::-1], r)
        return (n-1-c, n-1-b), tuple(n-1-i for i in reversed(path))

    blocks = []
    for block in period:
        i = blocks[-1][1]+1 if blocks else 0
        blocks.append((i, i+len(block)-1))
    first = next(i for i, (a, _) in enumerate(blocks) if a == p)
    blocks = blocks[first:] + [(a+width, b+width) for a, b in blocks[:first+1]]
    base = [v for block in period for v in block]

    def rank(i):
        return base[i % width] + i//width - base[p]

    def u(i):
        return mean[i % width]/mean[p]

    def choose(a, b):
        if a == b:
            return b
        # k*b-a >= h  iff  h*(b-1) >= a-b/R.
        x, y = u(a), u(b)
        if y == 1:
            return a if x <= y/r else b
        return a if compare_h(r, (x-y/r)/(y-1)) >= 0 else b

    reps = [choose(a, b) for a, b in blocks]
    ell = copies//2
    q = max(0, rank(reps[0]))
    if rank(reps[0]) < 0:
        reps[-1] = p+width
    j = next(i for i in range(1, len(reps)) if rank(reps[i]) > q)
    b, c = blocks[j-1][1], blocks[j][0]
    v, w = reps[j-1], reps[j]
    last = p + (q+ell+1)*width
    if rank(c) > q:
        middle = [last]
    elif compare_h(r, (2+u(w)-u(c)/r)/(1+u(c))) > 0:
        middle = [w, last]
    elif u(c)+u(w) <= 4:
        middle = [c+ell*width, w+ell*width]
    else:
        middle = [p+(q+1)*width, last]
    path = [c] + middle + [v]
    if v != b:
        path.append(b)
    hard, marked = set(hard), set(marked)

    def directed(i, j):
        return i != j and ranks[j]-ranks[i]+(copies if j < i else 0) <= ell

    for shift in range(0, n, width):
        src, dst = (b+shift) % n, (c+shift) % n
        route = tuple((index+shift) % n for index in path)
        if (src, dst) not in marked or not all(map(directed, route, route[1:])):
            raise AssertionError("Invalid reverse path")

        def cost(i):
            return units[i] if i in (src, dst) else r*units[i]

        length = sum(cost(i)+cost(j) for i, j in zip(route, route[1:])
                     if (i, j) not in hard)
        ratio = Q(length, units[src]+units[dst])
        if compare_h(r, (ratio-1)/r) > 0 or (r == 1 and ratio <= 2):
            return (src, dst), route
    raise AssertionError("No rotation meets the bound")

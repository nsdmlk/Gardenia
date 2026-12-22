"""Certificates for a ring of ordered weight pairs. See paper2/BRIDGE_BOUND.md.

A singleton may be supplied as (u,u): treating it as a pair only weakens
the estimates. True means W <= t in every tournament containing the ring.
"""

from fractions import Fraction as Q


def _data(r, t, blocks):
    r, t = Q(r), Q(t)
    pairs = [(Q(x), Q(y)) for x, y in blocks]
    if r < 1 or not r + 1 <= t <= 2 * r:
        raise ValueError("Need R >= 1 and R+1 <= T <= 2R")
    if len(pairs) < 2 or any(min(pair) <= 0 for pair in pairs):
        raise ValueError("Need at least two blocks with positive weights")
    unit = min(map(min, pairs))
    return (t - 1) / r, t / r, [(x / unit, y / unit) for x, y in pairs]


def scale_certificate(r, t, blocks):
    """Return a working scale c in [1,h] or None. Use exact endpoint tests."""
    h, k, pairs = _data(r, t, blocks)
    # A pair is retained iff c > f. Once retained, it requires c >= need.
    events = sorted((k * max(x, y) - min(x, y), max(min(x, y), x + y - h))
                    for x, y in pairs)
    c = Q(1)
    for f, need in events:
        if c <= f:
            return c
        c = max(c, need)
        if c > h:
            return None
    return c


def _cross(h, k, pairs, start, end, station):
    """Best reachable F for each state (station still at B / already at A)."""
    x, y = pairs[station]
    old, new = h * pairs[start][1], None
    index = start
    while True:
        index = (index + 1) % len(pairs)
        a, b = pairs[index]
        choices = [(k * b - a, h * a), (h * b, k * a - b)]
        if index == end:
            choices = [(None, h * a)]
        stay = move = None
        for f, g in choices:
            switched = ((old is not None and old + g >= x + y)
                        or (new is not None and new + g >= 2 * x))
            if index == end:
                return switched
            if old is not None and old + g >= 2 * y:
                stay = f if stay is None else max(stay, f)
            if switched:
                move = f if move is None else max(move, f)
        old, new = stay, move
        if old is None and new is None:
            return False


def bridge_certificate(r, t, blocks, retained):
    """Check the two directions of the alternating propagation for a subset.

    A forward transfer is reversible by contraposition on strict directions.
    Here both propagations follow from the same numerical inequalities.
    """
    h, k, pairs = _data(r, t, blocks)
    keep = sorted(set(retained))
    if not keep or keep[0] < 0 or keep[-1] >= len(pairs):
        raise ValueError("Need a nonempty subset of block indices")
    return all(_cross(h, k, pairs, start, end, station)
               for start, end in zip(keep, keep[1:] + keep[:1])
               for station in keep)


def levels_bound(r, levels, bits=40):
    """Bracket the threshold h*k*(k-1)**(levels-1) >= 2 on [R+1,2R].

    Count distinct block minima, including singleton weights. This test can
    be weaker than C0. It is independent of the number of distinct ratios.
    """
    r = Q(r)
    if (r < 1 or not isinstance(levels, int) or levels < 1
            or not isinstance(bits, int) or bits < 1):
        raise ValueError("Need R >= 1 and positive integer levels and bits")
    lo, hi = r + 1, 2 * r
    for _ in range(bits):
        t = (lo + hi) / 2
        h, k = (t - 1) / r, t / r
        if h * k * (k - 1) ** (levels - 1) >= 2:
            hi = t
        else:
            lo = t
    return lo, hi


def diagonal_certificate(r, t, blocks, retained, offset):
    """Check only transfers matched by i + j = offset in the retained order."""
    h, k, pairs = _data(r, t, blocks)
    keep = sorted(set(retained))
    if not keep or keep[0] < 0 or keep[-1] >= len(pairs):
        raise ValueError("Need a nonempty subset of block indices")
    n = len(keep)
    return all(_cross(h, k, pairs, start, keep[(i + 1) % n], keep[(offset - i) % n])
               for i, start in enumerate(keep))


def diagonal_bound(r, blocks, offset):
    """Upper bound from one reflected matching, retaining every block."""
    r = Q(r)
    _, _, pairs = _data(r, r + 1, blocks)
    n = len(pairs)
    return 1 + r * max((a + b) / (pairs[(offset - i) % n][1]
                                   + pairs[(offset - i + 1) % n][0])
                       for i, (a, b) in enumerate(pairs))


def obstruction_word(r, t, trial):
    """Return one normalized word and its dilation for the all-stations test.

    At each end (1,1) represents a singleton. Concatenating dilates does not
    give a lower bound for C*. The same data admit a diagonal upper certificate.
    """
    r, t, trial = map(Q, (r, t, trial))
    if not (r > 1 and r + 1 <= t < trial and 2 * trial >= 3 * r + 1
            and 2 * trial**2 - (3 * r + 1) * trial - r**2 + r < 0):
        raise ValueError("Need R+1 <= T < trial < C0 and trial >= (3R+1)/2")
    h, k = (trial - 1) / r, trial / r
    z = h
    word = [(Q(1), Q(1))]
    while z > 2 - h:
        x = max(Q(1), (3 - z) / k)
        y = k * x + z - 2
        word.append((x, y))
        z = k * y - x
    word.append((Q(1), Q(1)))
    return word, 1 + (trial - t) / r


def mirrored_obstruction(r, t, trial):
    """Build the finite example separating all-stations and diagonal tests."""
    word, factor = obstruction_word(r, t, trial)
    h = (Q(t) - 1) / Q(r)
    scales = [Q(1)]
    while scales[-1] <= h:
        scales.append(scales[-1] * factor)
    return [(x * d, y * d) for d in scales + scales[::-1] for x, y in word]

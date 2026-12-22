"""Uniform certificates from endpoint weight ratios. See paper2/RATIO_BOUND.md."""

from fractions import Fraction as Q

from theorem.finite_bound import enclose


def _normalized(ratio):
    """Smallest pair of this ratio with both entries at least one."""
    if ratio <= 0:
        raise ValueError("Endpoint weights must have a positive ratio")
    return max(Q(1), 1 / ratio), max(Q(1), ratio)


def split_bound(r, ratios):
    """Best common-threshold certificate for the given set of u_B/u_A.

    Return (upper bound, number of distinct low ratios assigned to B).
    Cover all comparable endpoint pairs, including paths in the DAG.
    An empty input represents no mandatory comparisons.
    """
    r = Q(r)
    if r < 1:
        raise ValueError("Need R >= 1")
    pairs = [_normalized(v) for v in sorted(set(map(Q, ratios)))]

    def cost(i):
        # The largest low ratio minimizes G_B. The smallest high minimizes F_A.
        bounds = [r + 1]
        if i:
            xl, yl = pairs[i - 1]
            bounds.append((r * (2 + yl) + 1) / (1 + xl))
        if i < len(pairs):
            xh, yh = pairs[i]
            bounds.append((r * (2 + xh) + 1) / (1 + yh))
            if i:
                bounds.append(r * (2 + xh + yl) / (yh + xl))
        return max(bounds)

    return min((cost(i), i) for i in range(len(pairs) + 1))


def count_bound(r, count, bits=36):
    """Enclose the worst split certificate over sets of at most count ratios."""
    if not isinstance(count, int) or count < 0:
        raise ValueError("Need a nonnegative integer count")
    return enclose(r, count + 3, bits)


def obstruction_chain(r, t, ratios):
    """Return descending ratios covering [2-h,h], or () if the test succeeds.

    Nonempty output obstructs this test alone. It does not certify a forced cycle.
    """
    r, t = Q(r), Q(t)
    if not 1 <= r or not r + 1 <= t <= 2 * r:
        raise ValueError("Need R >= 1 and R+1 <= T <= 2R")
    h, k = (t - 1) / r, t / r
    z = h
    chain = []
    for ratio in sorted(set(map(Q, ratios)), reverse=True):
        x, y = _normalized(ratio)
        f, g = k * y - x, k * x - y
        if f < z and g < 2 - z:
            chain.append(ratio)
            z = f
            if z < 2 - h:
                return tuple(chain)
    return ()


if __name__ == "__main__":
    for d in (0, 1, 2, 3, 5, 10):
        _, upper = count_bound(2, d)
        units = -(-upper * 10**9 // 1)
        print(f"D <= {d:2d}  E/P <= {units // 10**9}.{units % 10**9:09d}")

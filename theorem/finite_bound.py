"""Certified finite-size bounds for arbitrary compatible DAGs. See FINITE_BOUND.md."""

from fractions import Fraction as Q


def certifies(r, blocks, t):
    """Sufficient test for E <= t*P when min(width, columns) <= blocks.

    A False result says nothing about the existence of a counterexample.
    For at most three blocks use the earlier bounds in FRONTIER.md.
    """
    if not isinstance(blocks, int) or blocks < 1 or r < 1:
        raise ValueError("Need a positive integer size and R >= 1")
    r, t = Q(r), Q(t)
    if blocks <= 2:
        return t >= r
    if blocks == 3:
        return t >= r + 1
    if 2*t < 3*r+1:
        return False
    if 2*t*t-(3*r+1)*t-r*r+r >= 0:
        return True
    h, k = (t-1)/r, t/r
    beta = h
    for _ in range(blocks-3):
        beta = min(h, max(k-(3-beta)/k, k*k-1-k*(2-beta)))
        if beta+h < 2:
            return False
    return True


def enclose(r, blocks, bits=36):
    """Bracket the sufficient threshold, not the unknown sharp constant."""
    r = Q(r)
    if not isinstance(bits, int) or bits < 1:
        raise ValueError("Need a positive bisection count")
    low = r if blocks <= 2 else r+1 if blocks == 3 else (3*r+1)/2
    if certifies(r, blocks, low):
        return low, low
    high = 2*r
    for _ in range(bits):
        mid = (low+high)/2
        if certifies(r, blocks, mid):
            high = mid
        else:
            low = mid
    return low, high


if __name__ == "__main__":
    for size in (3, 4, 5, 6, 8, 10, 12, 16, 24, 32):
        _, upper = enclose(2, size)
        # Round upwards so the printed decimal is itself a valid bound.
        d = -(-upper*10**9 // 1)
        print(f"m <= {size:2d}  E/P <= {d // 10**9}.{d % 10**9:09d}")

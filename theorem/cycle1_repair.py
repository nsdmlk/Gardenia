"""Reproduce the general repair tests and the independent Cycle 1 merge audit."""

from fractions import Fraction as Q
from itertools import combinations

from .clock_repair import ClockProblem
from .gardenia import CHANNELS, load
from .sparse_repair import fewest, limited
from .verify import all_orders


def direction_profile(x, y, *, relative=False):
    """All exact thresholds for the number of X_i preceding matched Y_i."""
    p = ClockProblem(x, y, 0, 2000, scales=(x, y) if relative else None)
    return [p.optimal(x_first=(g, g)) for g in range(len(x)+1)]


def audit_profile(x, y, profile, *, relative=False):
    """Check positive thresholds independently over all Cycle 1 merges.

    Each proposed minimum must permit exactly its stated offsets. An interval
    of positive length would permit reducing the radius at an interior point.
    This check uses strict input monotonicity and a nondegenerate clock domain.
    """
    if not __debug__:
        raise RuntimeError("Run without -O to enable the verification assertions")
    n = len(x)
    assert n == len(y) and all(u < v for chain in (x, y)
                                for a, b in zip(chain, chain[1:]) for u, v in zip(a, b))
    limits = []
    for opt in profile:
        e = opt.radius
        assert e > 0
        scale = e.denominator
        grid = []
        for row in x:
            # q is the number of Y rows before this X row in the merge.
            left, right = [], []
            for other in y:
                assert all(int(z) == z and z > 0 for z in row + other)
                d = [int(b-a)*scale for a, b in zip(row, other)]
                w = [(int(a+b) if relative else 2)*e.numerator for a, b in zip(row, other)]
                left.append(max(z-s for z, s in zip(d, w)))
                right.append(min(z+s for z, s in zip(d, w)))
            grid.append([(max([0] + left[:q]), min([2000*scale] + right[q:]))
                         for q in range(n+1)])
        limits.append(grid)
    seen = [set() for _ in profile]
    count = 0
    for slots in combinations(range(2*n), n):
        count += 1
        g = sum(t <= 2*i for i, t in enumerate(slots))
        domain = profile[g].radius.denominator
        a, b = 0, 2000 * domain
        for i, t in enumerate(slots):
            lbound, ubound = limits[g][i][t-i]
            a, b = max(a, lbound), min(b, ubound)
            if a > b:
                break
        if a <= b:
            assert a == b
            seen[g].add(Q(a, domain))
    for opt, offsets in zip(profile, seen, strict=True):
        assert offsets and tuple((c, c) for c in sorted(offsets)) == opt.offsets
    return count


def audit_orders(x, y):
    """Classify every Gardenia interleaving. No interval graph or edit solver."""
    n = len(x)
    if n != len(y):
        raise ValueError("Each width requires both observations")
    results = {}
    count = 0
    for slots, (d, rise, fall) in zip(combinations(range(2*n), n), all_orders(x, y),
                                      strict=True):
        count += 1
        # i-th X precedes i-th Y iff at most i Y rows precede it (zero based).
        signs = tuple(pos <= 2*i for i, pos in enumerate(slots))
        label = "X<Y" if all(signs) else "Y<X" if not any(signs) else "mixed"
        # For c in [0,2000], find the least 4e for this order in milliseconds.
        four = max(2*d, 2*rise if rise is not None else 0,
                   2*(fall-2000) if fall is not None else 0,
                   rise + fall if rise is not None and fall is not None else 0)
        old = results.get(label)
        if old is not None and old[0] < four:
            continue
        a = max(0, 2*fall - four) if fall is not None else 0
        b = min(4000, four - 2*rise) if rise is not None else 4000
        if old is None or old[0] > four:
            results[label] = (four, [])
        results[label][1].append((slots, Q(a, 2), Q(b, 2)))
    return count, {key: (Q(four, 4), orders) for key, (four, orders) in results.items()}


def main():
    x, y = load()
    for label, a, b, scales in (
        ("absolute", 0, 2000, None), ("relative", 0, 2000, (x, y)),
        ("absolute", 0, 0, None), ("absolute", 2000, 2000, None),
    ):
        problem = ClockProblem(x, y, a, b, scales=scales)
        opt = problem.optimal()
        print(label, (a, b), opt, "strict:", problem.strict_offsets(opt.radius))
        if scales is None:
            print("fewest edits, unrestricted / at optimum:",
                  fewest(problem).changes, fewest(problem, opt.radius).changes)
    problem = ClockProblem(x, y, 0, 2000)
    for k in range(2, 7):
        result = limited(problem, k)
        if result is None:
            print(k, "infeasible")
            continue
        print(k, "edits:", result.budget, "ms at", result.offsets)
        for r, j, delta in result.witness.edits:
            name = ("X" if r < len(x) else "Y") + str(1 + r % len(x))
            print("  ", name, CHANNELS[j], delta)
    count, modes = audit_orders(x, y)
    print("Merges checked:", count)
    for name, data in modes.items():
        print(name, *data)
    for relative in (False, True):
        profile = direction_profile(x, y, relative=relative)
        print("Relative:", relative, "merges:", audit_profile(x, y, profile, relative=relative))
        for g, opt in enumerate(profile):
            print(g, opt.radius, opt.offsets)


if __name__ == "__main__":
    main()

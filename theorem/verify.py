"""Independent exhaustive checks. Run from the repository root with python -m theorem.verify."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from random import Random

from .gardenia import load
from .order import Fit, merge, optimize


def check_fit(chains, shifts, fit: Fit) -> None:
    """Verify the actual correction, the row identities and all channel orders."""
    indices = [0] * len(chains)
    errors = []
    previous = None
    for (s, i), row in zip(fit.order, fit.fitted, strict=True):
        assert 0 <= s < len(chains) and i == indices[s]
        indices[s] += 1
        original = chains[s][i]
        assert len(row) == len(original)
        errors.extend(abs(v + shifts[s] - w) for v, w in zip(row, original))
        if previous is not None:
            assert all(a <= b for a, b in zip(previous, row))
        previous = row
    assert indices == list(map(len, chains))
    assert max(errors) == fit.radius


def all_orders(x, y):
    """Enumerate each interleaving and retain all directed pair constraints.

    Integral inputs only. For each order, twice the error is
    max(d, rise+c, fall-c), where absent directions have no constraint.
    This oracle never compares a candidate row to a suffix extremum.
    """
    n, p = len(x), len(y)
    rows = list(x) + list(y)
    if not all(int(v) == v for row in rows for v in row):
        raise ValueError("The enumeration oracle requires integral entries")
    gap = [[max(int(a) - int(b) for a, b in zip(u, v)) for v in rows] for u in rows]
    d = max(
        [0]
        + [gap[i][k] for i, k in combinations(range(n + p), 2) if (i < n) == (k < n)]
    )
    for slots in combinations(range(n + p), n):
        # X_k has slots[k]-k rows of Y before it. Check every cross pair.
        rise = fall = None
        for k, pos in enumerate(slots):
            for i in range(n, n + pos - k):
                if fall is None or gap[i][k] > fall:
                    fall = gap[i][k]
            for i in range(n + pos - k, n + p):
                if rise is None or gap[k][i] > rise:
                    rise = gap[k][i]
        yield d, rise, fall


def brute(x, y, a, b):
    """Exact continuous optimum by full enumeration, including all optimal c.

    Evaluate both endpoints and the crossing of the two sloped lines of
    each merge. For integral bounds use half units for c and quarters for e.
    """
    if int(a) != a or int(b) != b or a > b:
        raise ValueError("Use integral ordered endpoints")
    lo, hi = 2 * int(a), 2 * int(b)
    best = None
    winners = []
    count = 0
    for d, rise, fall in all_orders(x, y):
        count += 1
        if rise is None:
            c = hi
        elif fall is None:
            c = lo
        else:
            c = min(hi, max(lo, fall - rise))
        score = max(
            2 * d,
            2 * rise + c if rise is not None else 0,
            2 * fall - c if fall is not None else 0,
        )
        if best is None or score < best:
            winners = []
            best = score
        if score == best:
            start = max(lo, 2 * fall - best) if fall is not None else lo
            end = min(hi, best - 2 * rise) if rise is not None else hi
            winners.append((start, end))
    joined = []
    for start, end in sorted(winners):
        assert start <= end
        if joined and start <= joined[-1][1]:
            joined[-1][1] = max(joined[-1][1], end)
        else:
            joined.append([start, end])
    return count, Q(best, 4), tuple((Q(u, 2), Q(v, 2)) for u, v in joined)


def check_free(x, y, a, b):
    count, radius, intervals = brute(x, y, a, b)
    answer = optimize(x, y, a, b)
    assert (answer.radius, answer.offsets) == (radius, intervals), (x, y, a, b)
    for start, end in intervals:
        for c in {start, (start + end) / 2, end}:
            fit = merge([x, y], [0, c])
            assert fit.radius == radius
            check_fit([x, y], [0, c], fit)
    return count


def small_tables():
    # All monotone two-row, three-channel tables on {0,1,2}, including ties.
    columns = list(combinations_with_replacement(range(3), 2))
    tables = [tuple(zip(*cols)) for cols in product(columns, repeat=3)]
    checked = 0
    for x, y in product(tables, repeat=2):
        orders = list(all_orders(x, y))
        for doubled in range(-2, 3):
            c = Q(doubled, 2)
            expected = min(
                max(
                    2 * d,
                    2 * u + doubled if u is not None else 0,
                    2 * v - doubled if v is not None else 0,
                )
                for d, u, v in orders
            )
            fit = merge([x, y], [0, c])
            check_fit([x, y], [0, c], fit)
            assert 4 * fit.radius == expected
            checked += 1
    return checked


def random_tables(seed=140126, trials=1000):
    rng = Random(seed)
    for _ in range(trials):
        m = rng.randint(1, 6)
        x, y = [
            [[rng.randint(-8, 8) for _ in range(m)] for _ in range(rng.randint(1, 5))]
            for _ in range(2)
        ]
        a, b = sorted(rng.choices(range(-10, 11), k=2))
        check_free(x, y, a, b)
    return trials


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so the verification assertions are active")
    x, y = load()
    n = check_free(x, y, 0, 2000)
    print(f"Gardenia: {n} merges, complete optimum checked", flush=True)
    print(f"Noisy tables, continuous offset: {random_tables()} passed", flush=True)
    print(f"Monotone tables, fixed offset: {small_tables()} passed", flush=True)


if __name__ == "__main__":
    main()

"""Check exact path certificates against independently evaluated graph costs."""

from fractions import Fraction as Q
from itertools import product
from random import Random

import pytest

from theorem.five_sectors import pattern as five_pattern
from theorem.ranked_cycles import certificate, compare_h, pattern


def verify(period, copies, units, r):
    (b, c), path = certificate(period, copies, units, r)
    hard, tour, marked = pattern(period, copies)
    assert (b, c) in marked and path[0] == c and path[-1] == b
    assert len(set(path)) == len(path) <= 5
    assert set(zip(path, path[1:])) <= set(tour)
    s = [u if i in (b, c) else r*u for i, u in enumerate(units)]
    cost = sum(s[i]+s[j] for i, j in zip(path, path[1:]) if (i, j) not in hard)
    x = (Q(cost, s[b]+s[c])-1)/r
    # Separate polynomial checks, including the branch change at large R.
    g = 1+Q(1, r)
    assert x <= 1 or ((g+2)*x*(x+g-2) <= 2*g and 4*x*(x+g-2)+g*x <= 4*g)
    if r > 1:
        assert compare_h(r, x) > 0
    return path


def test_original_tournament_is_included():
    for n in (1, 2, 8):
        assert pattern([(0,)]+[(-1, 1)]*n, 5) == five_pattern(n)
    assert compare_h(1, 1) == 0
    assert compare_h(2, Q(12089, 10000)) > 0
    assert compare_h(2, Q(12090, 10000)) < 0


def test_small_ranked_cycles():
    # All normalized ranks for three rows in a period with three copies.
    for a, b in product(range(-2, 3), repeat=2):
        if a > 1 or b-a > 1 or b < 0:
            continue
        for per in [((0,), (a, b)), ((0, a), (b,)), ((0,), (a,), (b,))]:
            for units in product((1, 2, 3), repeat=3):
                for r in (1, 2, 12, 100):
                    verify(per, 3, units*3, r)


def test_weak_pair_and_two_light_rows():
    # B crosses the cut, A does not. At R=100 the weak pair can cost >4.
    per = [(0,), (-1, 1)]
    path = verify(per, 5, [1, Q(13, 10), Q(29, 20)]*5, 2)
    assert path == (1, 7, 8, 0)
    path = verify(per, 5, [1, Q(37, 20), Q(221, 100)]*5, 100)
    assert path == (1, 3, 9, 0)


def test_nonidentical_weights_and_reversal():
    rng = Random(77423)
    for _ in range(250):
        ell = rng.randrange(1, 6)
        copies = 2*ell+1
        lengths = [rng.randint(1, 2) for _ in range(rng.randint(1, 7))]
        n = sum(lengths)
        increments = [ell]*n
        for _ in range(n*ell-1):
            increments[rng.randrange(n)] -= 1
        rank = [0]
        for step in increments[:-1]:
            rank.append(rank[-1]+step)
        period = []
        for size in lengths:
            period.append(tuple(rank[:size]))
            rank = rank[size:]
        units = [rng.randint(1, 10) for _ in range(n*copies)]
        verify(period, copies, units, rng.choice([1, Q(4, 3), 2, 7, 11, 12, 100]))
    verify([(0, -1), (0, 1)], 5, [3, 1, 1, 3]*5, 2)


def test_reject_invalid_cycles():
    with pytest.raises(ValueError):
        pattern([(0,)], 4)
    with pytest.raises(ValueError):
        pattern([(0, 3)], 5)
    with pytest.raises(ValueError):
        certificate([(0,)], 3, [1, 2, 0], 2)


def stress():
    """Optional reproducible check against the explicitly built tournament."""
    from collections import Counter

    rng = Random(13)
    sizes = Counter()
    for t in range(18000):
        ell = rng.randint(1, 5)
        copies = 2*ell+1
        lengths = [rng.randint(1, 2) for _ in range(rng.randint(1, 9))]
        width = sum(lengths)
        steps = [ell]*width
        for _ in range(width*ell-1):
            steps[rng.randrange(width)] -= 1
        ranks = [0]
        for step in steps[:-1]:
            ranks.append(ranks[-1]+step)
        period = []
        for size in lengths:
            period.append(tuple(ranks[:size]))
            ranks = ranks[size:]
        r = rng.choice([1, Q(1001, 1000), 2, 5, 10, 11, 12, 15, 40, 500])
        units = ([rng.randrange(10, 30) for _ in range(width*copies)] if t % 2
                 else [rng.randrange(10, 35) for _ in range(width)]*copies)
        sizes[len(verify(period, copies, units, r))] += 1
    return dict(sorted(sizes.items()))


if __name__ == "__main__":
    print(stress())

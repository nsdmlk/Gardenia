"""Cross-check transfers against enumeration and explicit tournament distances."""

from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

import pytest

from theorem.bridge_bound import _cross, _data, bridge_certificate, scale_certificate
from theorem.five_sectors import _column
from theorem.ratio_bound import split_bound


def exhaustive(h, k, pairs, start, end, station):
    x, y = pairs[station]
    n = len(pairs)
    path = [pairs[(start + j) % n] for j in range(1, (end - start) % n or n)]
    for choice in product((0, 1), repeat=len(path)):
        outs, ins = [h * pairs[start][1]], []
        for (a, b), side in zip(path, choice):
            outs.append(h * b if side else k * b - a)
            ins.append(k * a - b if side else h * a)
        ins.append(h * pairs[end][0])
        for switch in range(len(outs)):
            if all(f + g >= (2*y if i < switch else x+y if i == switch else 2*x)
                   for i, (f, g) in enumerate(zip(outs, ins))):
                return True
    return False


def test_transfers():
    rng = Random(431)
    for _ in range(250):
        pairs = [(rng.randrange(10, 22), rng.randrange(10, 22)) for _ in range(6)]
        h, k, pairs = _data(2, Q("3.68"), pairs)
        indices = [rng.randrange(len(pairs)) for _ in range(3)]
        assert _cross(h, k, pairs, *indices) == exhaustive(h, k, pairs, *indices)


def test_both_older_checks_are_inconclusive():
    # Dense ratio grid very close to the old endpoint, with a heavy block.
    blocks = [(100, j) for j in range(128, 99, -1)]
    blocks += [(j, 100) for j in range(101, 129)] + [(200, 200), (100, 100)]
    t = Q("3.72")
    assert split_bound(2, [Q(y, x) for x, y in blocks])[0] > t
    assert 1 + 2 * max(x + y for x, y in blocks) / 200 > t
    assert scale_certificate(2, t, blocks) == 1
    assert bridge_certificate(2, t, blocks, range(len(blocks) - 2))
    assert bridge_certificate(2, t, [(1, 1), (5, 4), (6, 6)], [0])


def test_scale_sweep():
    rng = Random(23)
    for _ in range(350):
        blocks = [(10, 10)] + [(rng.randint(10, 18), rng.randint(10, 20))
                               for _ in range(5)]
        t = Q(rng.randint(300, 376), 100)
        h, k, pairs = _data(2, t, blocks)
        candidates = {Q(1), h}
        candidates.update(k * max(x, y) - min(x, y) for x, y in pairs)
        candidates.update(max(min(x, y), x + y - h) for x, y in pairs)
        valid = [c for c in candidates if 1 <= c <= h and all(
            k * max(x, y) - min(x, y) >= c or (min(x, y) <= c and x + y <= h + c)
            for x, y in pairs)]
        c = scale_certificate(2, t, blocks)
        assert c == min(valid, default=None)
        if c is not None:
            stops = [i for i, (x, y) in enumerate(pairs) if k * max(x, y) - min(x, y) < c]
            if stops:
                assert bridge_certificate(2, t, blocks, stops)


def test_all_three_pair_tournaments():
    hard = [(0, 1), (2, 3), (4, 5)]
    marked = [(1, 2), (3, 4), (5, 0)]
    fixed = set(hard + marked)
    free = [(i, j) for i, j in combinations(range(6), 2)
            if (i, j) not in fixed and (j, i) not in fixed]
    blocks = [(10, 10), (17, 18), (11, 10)]
    t = Q(7, 2)
    assert bridge_certificate(2, t, blocks, [0, 2])
    u = [x for pair in blocks for x in pair]
    for mask in product((0, 1), repeat=len(free)):
        incoming = [[] for _ in u]
        for i, j in hard + marked + [pair[::1 - 2*b] for pair, b in zip(free, mask)]:
            incoming[j].append((i, (i, j) in hard))
        values = []
        for b, a in marked:
            s = [2 * w for w in u]
            s[b], s[a] = u[b], u[a]
            values.append(Q(_column(incoming, s, b)[a], u[b] + u[a]))
        assert min(values) <= t


def test_boundaries():
    assert scale_certificate(1, 2, [(1, 1), (2, 2)]) == 1
    assert scale_certificate(2, 3, [(1, 1), (Q(6, 5), Q(6, 5))]) is None
    with pytest.raises(ValueError):
        scale_certificate(2, 3, [(0, 1), (1, 2)])
    with pytest.raises(ValueError):
        bridge_certificate(2, 4, [(1, 1), (2, 2)], [])


def test_number_of_minimum_levels():
    from theorem.bridge_bound import levels_bound

    for d in range(1, 5):
        lo, hi = levels_bound(2, d)
        assert lo * (lo - 1) * (lo - 2) ** (d - 1) < 2 ** (d + 2)
        assert hi * (hi - 1) * (hi - 2) ** (d - 1) >= 2 ** (d + 2)
        if d <= 3:
            assert 2 * hi**2 - 7 * hi - 2 < 0
    assert levels_bound(1, 100) == (2, 2)
    with pytest.raises(ValueError):
        levels_bound(2, 0)


def test_known_lower_witness_cannot_pass():
    # A genuine five-sector witness has W=17/5. No subset tested below can
    # certify the smaller value, even with separate choices per transfer.
    from theorem.five_sectors import witness

    _, _, units, _, marked = witness(8, 2, Q(122, 93), Q(258, 93))
    blocks = [(units[marked[i-1][1]], units[b]) for i, (b, _) in enumerate(marked)]
    t = Q("3.399")
    assert scale_certificate(2, t, blocks) is None
    for step in (1, 2, 3, 5, 7, 9, len(blocks)):
        assert not bridge_certificate(2, t, blocks, range(0, len(blocks), step))


def test_mixed_ring_needing_location_information():
    blocks = [(100, j) for j in range(128, 99, -1)]
    blocks += [(j, 100) for j in range(101, 129)] + [(100, 100)]
    blocks += [(x, x) for x in (110, 120, 130, 140)]
    assert len(blocks) == 62
    assert split_bound(2, [Q(y, x) for x, y in blocks])[0] == Q("3.76")
    s = min(y + b[0] for (_, y), b in zip(blocks, blocks[1:] + blocks[:1]))
    assert 1 + Q(2 * max(x + y for x, y in blocks), s) == Q("3.8")
    assert scale_certificate(2, Q("3.765"), blocks) is None
    assert bridge_certificate(2, Q("3.5"), blocks, range(60))


def test_separation_of_transfer_tests():
    from theorem.bridge_bound import (
        diagonal_bound, diagonal_certificate, mirrored_obstruction, obstruction_word,
    )

    t, trial = Q("3.75"), Q("3.76")
    word, factor = obstruction_word(2, t, trial)
    assert len(word) == 13 and factor == Q(201, 200)
    blocks = mirrored_obstruction(2, t, trial)
    n = len(blocks)
    assert n == 1690
    # Even allowing the smallest possible stationary cost, a whole word fails.
    h, k = (t - 1) / 2, t / 2
    extended = word + [(1 / factor, 1 / factor)]
    assert not _cross(h, k, extended, 0, len(word) - 1, len(word))
    assert not scale_certificate(2, t, blocks)
    cost = diagonal_bound(2, blocks, n - 1)
    assert cost <= 1 + 2 * factor / (trial / 2 - 1) < Q("3.285")
    assert diagonal_certificate(2, cost, blocks, range(n), n - 1)
    assert not bridge_certificate(2, t, blocks, range(n))
    with pytest.raises(ValueError):
        obstruction_word(2, t, 4)


def test_exhaustive_small_failure_of_every_fixed_subset():
    from theorem.bridge_bound import mirrored_obstruction

    # One pair between singletons, two scales in both directions. For this
    # check keep just the ascending part, with an extra unit singleton.
    blocks = mirrored_obstruction(2, 3, Q("3.5"))
    blocks = blocks[:len(blocks)//2] + [(1, 1)]
    assert len(blocks) == 7
    for size in range(1, len(blocks) + 1):
        for subset in combinations(range(len(blocks)), size):
            assert not bridge_certificate(2, 3, blocks, subset)

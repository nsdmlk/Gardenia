"""Independent small oracles enumerate merges, frozen cells and tied states."""

from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

import pytest

from theorem.clock_repair import ClockProblem, Span
from theorem.cycle1_repair import audit_orders
from theorem.gardenia import load
from theorem.order import Optimum
from theorem.sparse_repair import fewest, limited


def _orders(p, ties=False):
    def rec(k, i):
        if k == p.n and i == len(p.rows):
            yield ()
        if k < p.n:
            for rest in rec(k+1, i):
                yield ((k,),) + rest
        if i < len(p.rows):
            for rest in rec(k, i+1):
                yield ((i,),) + rest
        if ties and k < p.n and i < len(p.rows):
            for rest in rec(k+1, i+1):
                yield ((k, i),) + rest
    for groups in rec(0, p.n):
        rank = {v: s for s, group in enumerate(groups) for v in group}
        if all(rank[a] <= rank[b] for a, b in p.before):
            yield groups


def _merge(intervals):
    result = []
    for a, b in sorted(intervals):
        if result and a <= result[-1][1]:
            result[-1] = (result[-1][0], max(result[-1][1], b))
        else:
            result.append((a, b))
    return tuple(result)


def _oracle(p):
    # Fix one merge and one editable set at a time. Optimize the clock over
    # the resulting inequalities directly, without testing a clock grid.
    out = []
    for groups in _orders(p):
        order = [v for v, in groups]
        for flags in product((0, 1), repeat=p.m*len(order)):
            floors = [Q(0)]
            left, right = [(p.lower, Q(0))], [(p.upper, Q(0))]
            for a, b in combinations(order, 2):
                for j in range(p.m):
                    delta = p.rows[a][j] - p.rows[b][j]
                    s = sum(p.scales[v][j]*flags[v*p.m+j] for v in (a, b))
                    if a < p.n <= b:
                        right.append((-delta, s))
                    elif b < p.n <= a:
                        left.append((delta, s))
                    elif delta > 0:
                        floors.append(delta/s if s else None)
            for f, u in left:
                for g, v in right:
                    if f > g:
                        floors.append((f-g)/(u+v) if u+v else None)
            if None not in floors:
                out.append((sum(flags), max(floors), left, right))
    return out


def _at(out, e):
    choices = [(k, max(f-u*e for f, u in left), min(g+v*e for g, v in right))
               for k, radius, left, right in out if radius <= e]
    if not choices:
        return None, (), ()
    k = min(val[0] for val in choices)
    return (k, _merge((a, b) for j, a, b in choices if j == k),
            _merge((a, b) for _, a, b in choices))


def _strict_oracle(p, c, e, distinct):
    for groups in _orders(p, not distinct):
        prev = None
        for g in groups:
            centers = {v: [t - (c if v >= p.n else 0) for t in p.rows[v]] for v in g}
            lo = [max(centers[v][j]-e*p.scales[v][j] for v in g) for j in range(p.m)]
            hi = [min(centers[v][j]+e*p.scales[v][j] for v in g) for j in range(p.m)]
            if any(a > b for a, b in zip(lo, hi)):
                break
            if prev is not None and any(a >= b for a, b in zip(prev, hi)):
                break
            prev = lo if prev is None else list(map(max, prev, lo))
        else:
            return True
    return False


def _check(p, w, e, *, strict=False):
    ranks = {v: i for i, g in enumerate(w.groups) for v in g}
    assert sorted(v for g in w.groups for v in g) == list(range(len(p.rows)))
    assert all(ranks[a] < ranks[b] for a, b in p.chains)
    assert all(ranks[a] <= ranks[b] for a, b in p.before)
    assert p.lower <= w.clock <= p.upper
    for a, b in combinations(range(len(p.rows)), 2):
        if ranks[a] == ranks[b]:
            assert w.fitted[a] == w.fitted[b]
        else:
            u, v = sorted((a, b), key=ranks.get)
            for x, y in zip(w.fitted[u], w.fitted[v]):
                assert x < y if strict else x <= y
    actual = []
    for i, row in enumerate(w.fitted):
        for j, value in enumerate(row):
            diff = value + (w.clock if i >= p.n else 0) - p.rows[i][j]
            assert abs(diff) <= e * p.scales[i][j]
            if diff:
                actual.append((i, j, diff))
    assert tuple(actual) == w.edits


def _examples(seed, n):
    rng = Random(seed)
    for t in range(n):
        nx, ny, m = ((1, 1, 3), (1, 2, 2), (2, 2, 1), (2, 2, 2))[t % 4]
        data = [[[rng.randint(-4, 4) for _ in range(m)] for _ in range(h)] for h in (nx, ny)]
        scales = [[[Q(rng.randint(1, 5), rng.randint(1, 3)) for _ in range(m)]
                   for _ in range(h)] for h in (nx, ny)]
        a, b = sorted(rng.choices(range(-4, 5), k=2))
        arc = (rng.randrange(nx), nx + rng.randrange(ny))
        before = [arc if t % 2 else arc[::-1]] if t % 3 else []
        yield ClockProblem(*data, a, b, scales=scales, before=before)


def test_weighted_free_clock_edit_counts_and_all_optimal_offsets():
    for p in _examples(20261222, 32):
        out = _oracle(p)
        e = min(v[1] for v in out)
        assert p.optimal() == Optimum(e, _at(out, e)[2])
        for budget in {e, e + Q(1, 2), Q(0), p.cap()}:
            k, spans, weak = _at(out, budget)
            assert p.weak_offsets(budget) == weak
            actual = fewest(p, budget)
            if k is None:
                assert actual is None
                continue
            assert (actual.changes, actual.offsets) == (k, spans)
            _check(p, actual.witness, budget)
        for k in range(p.m*len(p.rows)+1):
            result = limited(p, k)
            best = min((v[1] for v in out if v[0] <= k), default=None)
            if best is None:
                assert result is None
                continue
            assert (result.budget, result.changes, result.offsets) == (best, *_at(out, best)[:2])
            _check(p, result.witness, best)


def test_strict_with_ties_against_every_order_and_pairing():
    for p in _examples(411, 80):
        for e in {Q(0), p.optimal().radius, Q(1)}:
            cuts = {p.lower, p.upper}
            for v in p.cross:
                for sign in (1, -1):
                    c = v.difference + sign * e * (v.sx + v.sy)
                    if p.lower <= c <= p.upper:
                        cuts.add(c)
            cuts = sorted(cuts)
            for distinct in (False, True):
                spans = p.strict_offsets(e, distinct=distinct)
                for c in cuts + [(x+y)/2 for x, y in zip(cuts, cuts[1:])]:
                    expected = _strict_oracle(p, c, e, distinct)
                    assert any((a < c or (a == c and left)) and (c < b or (c == b and right))
                               for a, b, left, right in spans) == expected
                    fit = p.witness(c, e, strict=True, distinct=distinct)
                    assert bool(fit) == expected
                    if fit:
                        _check(p, fit, e, strict=True)


def test_strict_contacts_and_nonattainment():
    p = ClockProblem([[0, 2]], [[2, 0]], 0, 0)
    assert p.strict_offsets(1) == (Span(0, 0, True, True),)
    assert p.strict_offsets(1, distinct=True) == ()
    assert p.witness(0, 1, strict=True).groups == ((0, 1),)
    q = ClockProblem([[0, 4]], [[2, 3]], 0, 0)
    assert q.optimal().radius == Q(1, 2)
    assert q.strict_offsets(Q(1, 2)) == ()
    assert q.strict_offsets(Q(501, 1000))
    p = ClockProblem([[1]], [[1]], -1, 1)
    assert p.strict_offsets(0, distinct=True) == (
        Span(-1, 0, True, False), Span(0, 1, False, True))
    assert p.strict_offsets(0) == (Span(-1, 1, True, True),)


def test_one_edit_can_need_the_full_observed_range():
    p = ClockProblem([[1]], [[-1]], 0, 0, before=[(0, 1)])
    assert fewest(p).changes == 1
    assert limited(p, 1).budget == 2
    assert limited(p, 1, cap="1.99") is None
    assert limited(p, 2).budget == 1


def test_gardenia_tradeoff_and_fixed_clocks():
    x, y = load()
    p = ClockProblem(x, y, 0, 2000)
    assert fewest(p).offsets == ((1051, 1052),)
    assert limited(p, 2) is None
    for k, e, c in [(3, 207, 1051), (4, Q("103.5"), Q("947.5")),
                    (5, 78, 993), (6, Q("51.75"), Q("947.5"))]:
        fit = limited(p, k)
        assert (fit.budget, fit.changes, fit.offsets) == (e, k, ((c, c),))
        _check(p, fit.witness, e)
    for c, e, k in [(0, Q("525.5"), 40), (2000, 101, 37)]:
        fixed = ClockProblem(x, y, c, c)
        assert fewest(fixed).changes == 22
        assert fewest(fixed, e).changes == k
        assert fixed.strict_offsets(e) == ()
    rel = ClockProblem(x, y, 0, 2000, scales=(x, y))
    c = Q(1377332, 1355)
    assert rel.optimal() == Optimum(Q(9, 6775), ((c, c),))
    assert rel.strict_offsets(Q(9, 6775)) == ()
    _check(rel, rel.witness(c, Q(9, 6775)), Q(9, 6775))


def test_direction_branches_and_all_184756_merges():
    x, y = load()
    p = ClockProblem(x, y, 0, 2000)
    assert p.weak_offsets(101) == ((849, 1046), (2000, 2000))
    assert p.strict_offsets(101) == (Span(849, 1046, False, False),)
    assert p.weak_offsets(126) == ((799, 1096), (1950, 2000))
    assert p.strict_offsets(126) == (Span(799, 1096, False, False),
                                     Span(1950, 2000, False, True))
    q = ClockProblem(x, y, 0, 2000, before=[(0, 10), (17, 7)])
    assert q.optimal() == Optimum(126, ((1950, 1950),))
    assert not q.strict_offsets(126)
    assert q.strict_offsets("126.001")
    count, modes = audit_orders(x, y)
    assert count == 184756
    assert modes == {
        "X<Y": (Q("51.75"), [(tuple(range(0, 20, 2)), Q("947.5"), Q("947.5"))]),
        "Y<X": (101, [(tuple(range(1, 20, 2)), 2000, 2000)]),
        "mixed": (126, [((0, *range(3, 20, 2)), 1950, 1950)]),
    }


def test_bad_inputs():
    for kwargs in ({"scales": ([[1]], [[0]])}, {"scales": ([[1], [2]], [[1]])},
                   {"before": [(1, 0), (0, 1)]}, {"before": [(2, 0)]}):
        with pytest.raises(ValueError):
            ClockProblem([[0]], [[1]], 0, 1, **kwargs)
    with pytest.raises(TypeError):
        ClockProblem([[0.1]], [[1]], 0, 1)
    p = ClockProblem([[1]], [[0]], 0, 1)
    with pytest.raises(ValueError):
        p.witness(2, 0)
    with pytest.raises(ValueError):
        fewest(p, -1)
    with pytest.raises(ValueError):
        limited(p, -1)


def test_exact_direction_counts_and_ranges_against_merge_enumeration():
    rng = Random(821)
    for _ in range(42):
        n = rng.randint(1, 4)
        x, y = ([[rng.randint(-4, 4) for _ in range(2)] for _ in range(n)]
                for _ in range(2))
        s = tuple([[rng.randint(1, 4) for _ in range(2)] for _ in range(n)]
                  for _ in range(2))
        arc = (rng.randrange(n), n + rng.randrange(n))
        p = ClockProblem(x, y, -2, 4, scales=s, before=[arc] if rng.randrange(2) else [])
        stats = []
        for groups in _orders(p):
            order = [v for v, in groups]
            k = sum(order.index(i) < order.index(n+i) for i in range(n))
            left, right = [(p.lower, 0)], [(p.upper, 0)]
            radius = Q(0)
            for i, j in combinations(order, 2):
                for ch in range(p.m):
                    gap = p.rows[i][ch] - p.rows[j][ch]
                    rate = p.scales[i][ch] + p.scales[j][ch]
                    if i < n <= j:
                        right.append((-gap, rate))
                    elif j < n <= i:
                        left.append((gap, rate))
                    else:
                        radius = max(radius, gap/rate)
            radius = max([radius] + [(f-g)/(u+v) for f, u in left
                                     for g, v in right if u+v])
            stats.append((k, radius, max(f-u*radius for f, u in left),
                          min(g+v*radius for g, v in right)))
        for lo in range(n+1):
            for hi in range(lo, n+1):
                best = min((e for k, e, _, _ in stats if lo <= k <= hi), default=None)
                if best is None:
                    with pytest.raises(ValueError):
                        p.optimal(x_first=(lo, hi))
                    continue
                expected = _merge((a, b) for k, e, a, b in stats if lo <= k <= hi and e == best)
                assert p.optimal(x_first=(lo, hi)) == Optimum(best, expected)
                if lo == hi:
                    w = p.counted_witness(expected[0][0], best, lo)
                    _check(p, w, best)
                    rank = {v: r for r, g in enumerate(w.groups) for v in g}
                    assert sum(rank[i] < rank[i+n] for i in range(n)) == lo


def test_relative_and_absolute_metrics_give_different_direction_thresholds():
    x, y = load()
    for scales, expected in [
        (None, [(Q("51.75"), Q("947.5")), (126, 1950), (101, 2000)]),
        ((x, y), [(Q(9, 6775), Q(1377332, 1355)), (Q(137, 23021), 2000),
                  (Q(131, 17663), 2000)]),
    ]:
        p = ClockProblem(x, y, 0, 2000, scales=scales)
        for counts, (e, c) in zip(((10, 10), (1, 9), (0, 0)), expected):
            assert p.optimal(x_first=counts) == Optimum(e, ((c, c),))
            _check(p, p.counted_witness(c, e, counts[0]), e)
    r = Q(137, 23021)
    assert [k for k in range(11) if p.counted_witness(2000, r, k)] == [1, 2]
    q = ClockProblem(x, y, 0, 2000, scales=(x, y), before=[(i+10, i) for i in range(10)])
    cap = Q(131, 17663)
    tied = q.witness(2000, cap, strict=True)
    _check(q, tied, cap, strict=True)
    assert tied.groups[0] == (0, 10)
    assert q.witness(2000, cap, strict=True, distinct=True) is None


@pytest.mark.parametrize("relative", [False, True])
def test_all_eleven_direction_counts_independent_audit(relative):
    from theorem.cycle1_repair import audit_profile, direction_profile

    x, y = load()
    profile = direction_profile(x, y, relative=relative)
    assert audit_profile(x, y, profile, relative=relative) == 184756

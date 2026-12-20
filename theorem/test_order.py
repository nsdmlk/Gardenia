"""Tests for common ordering and exact clock optimization."""

from fractions import Fraction as Q
from itertools import combinations, permutations
from random import Random

import pytest

from theorem.gardenia import load
from theorem.order import Optimum, merge, optimize
from theorem.verify import check_fit, random_tables


def test_two_overlapping_forbidden_intervals():
    x = [[10, 10], [14, 14]]
    y = [[13, 19]]
    assert optimize(x, y, 2, 6) == Optimum(Q("0.5"), ((4, 4),))
    fit = merge([x, y], [0, 4])
    assert fit.order == ((0, 0), (1, 0), (0, 1))
    assert fit.radius == Q("0.5")
    check_fit([x, y], [0, 4], fit)


def test_all_components_and_boundary_points():
    x, y = [[0, 0]], [[1, 3]]
    assert optimize(x, y, 0, 4) == Optimum(0, ((0, 1), (3, 4)))
    assert optimize(x, y, 1, 3) == Optimum(0, ((1, 1), (3, 3)))
    assert optimize(x, y, 2, 2) == Optimum(Q("0.5"), ((2, 2),))
    assert optimize(x, y, "1.5", "2.5") == Optimum(
        Q("0.25"), ((Q("1.5"), Q("1.5")), (Q("2.5"), Q("2.5")))
    )


def test_one_channel_ties_and_negative_offsets():
    assert optimize([[3], [3]], [[1]], -5, 5) == Optimum(0, ((-5, 5),))
    assert optimize([[4], [0]], [[1]], -5, 5) == Optimum(2, ((-5, 5),))
    assert optimize([[1, 1]], [[0, 0]], -1, -1) == Optimum(0, ((-1, -1),))


def test_raw_pair_bounds_can_fail_for_noisy_series():
    x, y = [[2, 1], [1, 0]], [[0, 2]]
    # Raw pairs and the internal violation individually need only 1/2.
    # Together the required orientations force a larger correction.
    for row in x:
        assert merge([[row], y], [0, 0]).radius == Q("0.5")
    assert merge([x], [0]).radius == Q("0.5")
    assert optimize(x, y, 0, 0).radius == merge([x, y], [0, 0]).radius == 1


def test_three_series_can_form_a_cycle():
    chains = [[[0, 2, 1]], [[1, 0, 2]], [[2, 1, 0]]]
    for pair in combinations(chains, 2):
        assert merge(pair, [0, 0]).radius == Q("0.5")
    fit = merge(chains, [0, 0, 0])
    assert fit.radius == 1
    check_fit(chains, [0, 0, 0], fit)


def test_three_series_against_all_legal_orders():
    rng = Random(913)
    labels = set(permutations((0, 0, 1, 1, 2)))
    for _ in range(40):
        chains = [
            [[rng.randint(-5, 5) for _ in range(3)] for _ in range(n)]
            for n in (2, 2, 1)
        ]
        offsets = [0, 2, -3]
        fit = merge(chains, offsets)
        check_fit(chains, offsets, fit)
        scores = []
        for order in labels:
            iters = list(map(iter, chains))
            rows = [[v - offsets[s] for v in next(iters[s])] for s in order]
            scores.append(
                max(
                    [0]
                    + [x - y for a, b in combinations(rows, 2) for x, y in zip(a, b)]
                )
            )
        assert 2 * fit.radius == min(scores)


def test_continuous_clock_against_enumeration():
    assert random_tables(seed=109, trials=100) == 100


def test_cycle_one_and_channel_exclusions():
    x, y = load()
    domain = (0, 2000)
    best = Optimum(Q("51.75"), ((Q("947.5"), Q("947.5")),))
    assert optimize(x, y, *domain) == best
    for c, radius in [(0, "525.5"), (2000, "101"), (Q("947.5"), "51.75")]:
        fit = merge([x, y], [0, c])
        check_fit([x, y], [0, c], fit)
        assert fit.radius == Q(radius) == optimize(x, y, c, c).radius

    def subset(cols):
        return optimize(
            *[[[row[j] for j in cols] for row in table] for table in (x, y)], *domain
        )

    assert subset([1, 4]) == best
    for j in range(6):
        expected = 0 if j in (1, 4) else best.radius
        assert subset([k for k in range(6) if k != j]).radius == expected


def test_exact_rational_inputs():
    x, y = [["0.1", "0.1"]], [["0.2", "0.4"]]
    assert optimize(x, y, "0.2", "0.2").radius == Q(1, 20)
    assert merge([x, y], [0, Q(1, 5)]).radius == Q(1, 20)


@pytest.mark.parametrize(
    "chains", [[], [[]], [[[1]], [[1, 2]]], [[[]]], [[[1], [0, 1]]]]
)
def test_invalid_dimensions(chains):
    with pytest.raises(ValueError):
        merge(chains, [0] * len(chains))


def test_invalid_parameters():
    with pytest.raises(ValueError):
        optimize([[0]], [[0]], 2, 1)
    with pytest.raises(ValueError):
        merge([[[0]]], [])
    with pytest.raises(TypeError):
        optimize([[0.1]], [[1]], 0, 1)

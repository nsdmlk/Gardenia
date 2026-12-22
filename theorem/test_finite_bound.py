"""Regression tests for upper certificates. No rounding of the input threshold."""

from fractions import Fraction as Q

import pytest

from theorem.finite_bound import certifies, enclose


@pytest.mark.parametrize("r", [Q(1001, 1000), Q(3, 2), 2, 3, 11, 100])
def test_threshold_brackets(r):
    previous = r+1
    for m in (4, 5, 6, 8, 12, 16, 24):
        low, high = enclose(r, m, bits=44)
        assert previous < low <= high
        assert certifies(r, m, high)
        assert not certifies(r, m, low-Q(1, 2**44))
        assert 2*high**2-(3*r+1)*high-r*r+r < 0
        assert high-low <= Q(r-1, 2**45)
        previous = high


def test_known_values():
    assert enclose(2, 2) == (2, 2)
    assert enclose(2, 3) == (3, 3)
    assert enclose(2, 4) == (Q(7, 2), Q(7, 2))
    assert enclose(1, 1000) == (2, 2)
    assert not certifies(2, 6, Q("3.676174977"))
    assert certifies(2, 6, Q("3.676174978"))
    assert not certifies(2, 7, Q("3.676174978"))


def test_recurrence_against_direct_inequalities():
    for r in (Q(3, 2), Q(2), Q(20)):
        t = (3*r+1)/2 + (r-1)/8
        h, k = (t-1)/r, t/r
        for z in (2-h, Q(1), h):
            floor = max(k-(3-z)/k, k*k-1-k*(2-z))
            # The two boundary lines meet when a=b=1. On either side,
            # the minimizing pair has one coordinate equal to one.
            a = max(1, (3-z)/k)
            b = max(1, k*a+z-2)
            assert k*a-b == 2-z
            assert k*b-a == floor
            for i in range(1, 16):
                x = Q(i+9, 10)
                y = max(1, k*x+z-2)+Q(1, 100)
                assert k*y-x > floor


def test_invalid_bounds():
    for r, m in [(0, 4), (2, 0), (1, Q(5, 2))]:
        with pytest.raises(ValueError):
            certifies(r, m, 5)

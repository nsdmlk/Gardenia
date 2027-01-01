"""Regression and independent quadrature tests. No Arb dependency here."""

import csv
from math import cos, pi
import numpy as np
import pytest
from scipy.integrate import quad
from check_motion import HERE, FREQ, COEFF, moment, params, SHAPES, TIMES
from minimax import surrogate, cases, point, two


def test_normalisation_and_sign():
    def k(u):
        return float(COEFF @ np.cos(FREQ * u))

    assert min(k(u) for u in np.linspace(0, 1, 501)) >= -1e-14
    assert quad(k, 0, 1)[0] == pytest.approx(2 / pi * (1 + 0.061 / 3 + 0.014 / 5))
    for a in (0.0, 0.16, 0.58, 0.99, 0.99999):
        val = quad(lambda u: k(u) * min(1, (1 - u) / (1 - a)), 0, 1, points=[a])[0]
        assert moment(a) == pytest.approx(val, abs=1e-13)


def test_surrogate_duality():
    s = surrogate()
    h, c, d, x, a = s["h"], s["c"], s["d"], s["x"], s["a"]
    assert d > 0 and c > 3 * d and 0 < h < 1 / 3
    assert (d - c * h) == pytest.approx(c * h * x - d * x**9, abs=1e-12)
    grid = np.linspace(0, 1, 5001)
    assert np.max(abs(c * h * grid - d * grid**9)) <= d - c * h + 1e-12
    ratio = two(a) / two(1.0)
    delta = [
        quad(
            lambda u: cos(n * pi * u / 2) * (min(1, (1 - u) / (1 - a)) - ratio),
            0,
            1,
            points=[a],
        )[0]
        for n in (1, 3)
    ]
    assert delta[0] == pytest.approx(h * delta[1], abs=1e-12)
    assert delta[1] == pytest.approx(s["span"], abs=1e-12)
    assert max(abs(c * grid * delta[0] - d * grid**9 * delta[1])) == pytest.approx(
        s["risk"]
    )


def test_equal_signatures():
    for name, terms in SHAPES.items():
        peak, sl = params(name)
        assert 0 < peak <= 0.009 and sl > 0
        assert sum(b * moment(a) for b, a in terms) * peak == pytest.approx(
            0.009 * moment(0), abs=1e-16
        )
    for name, (a, b) in cases().items():
        if name in ["left", "base", "reverse"]:
            continue
        fn = two if name == "two" else moment if name == "three" else point
        assert b * fn(a) == pytest.approx(
            0.009 * fn(0 if name.startswith("point0") else 0.16), abs=1e-16
        )


def table(name, count):
    g = {}
    with (HERE / (name + ".csv")).open() as f:
        for row in csv.DictReader(f):
            k = int(row["n"]), float(row["power"]), float(row["delay_tau"])
            label = row.get("shape", row.get("name"))
            assert label not in g.setdefault(k, {})
            g[k][label] = float(row["threshold_us"])
    assert sum(map(len, g.values())) == count * len(TIMES)
    return g


def test_moving_equal_code():
    g = table("motion", 48)
    assert set(g[100, 1.9, 0]) == set(SHAPES)
    assert (
        0.0315
        < max(100 * (max(s.values()) / min(s.values()) - 1) for s in g.values())
        < 0.0317
    )
    for group in table("challengers", 45).values():
        for name in ("two", "three"):
            assert (
                max(group[name], group["left"]) / min(group[name], group["left"])
                < 1.000453
            )


def test_reversals():
    g = table("reversal", 15)
    for n in (100, 200, 400):
        before, after = g[n, 1.919, 0], g[n, 1.919, 0.375]
        assert before["point0.32"] / before["base"] > 1.00174
        for key, ref, floor in [
            ("gradient", "base", 0.000113),
            ("wide", "left", 0.000247),
        ]:
            assert before[ref] / before[key] > 1 + floor
            assert after[key] / after[ref] > 1 + floor

"""Exact two-mode reduction and moving-domain checks on bespoke pairs."""

from concurrent.futures import ProcessPoolExecutor
import csv

from math import exp, expm1, pi, sin, tan, log, cos
from scipy.optimize import brentq
from scipy.integrate import quad
import numpy as np
from check_motion import scan, moment, HERE, TIMES, POWERS


def surrogate():
    w = scan.U + 0.003

    def beam(u):
        return sum(exp(-(((w * u / 2 + b) / 30) ** 2)) for b in (-5, 5)) / 2

    def coeff(n):
        a = (n * n / scan.TAU - 0.43) * 0.122
        return (
            2
            * quad(lambda u: beam(u) * cos(n * pi * u / 2), 0.0, 1.0)[0]
            * (-expm1(-a) / a)
        )

    c, d = coeff(1), -coeff(3)
    h = brentq(
        lambda h: d - c * h - 8 / 9 * c * h * (c * h / (9 * d)) ** 0.125, 0.05, 0.07
    )
    x = (c * h / (9 * d)) ** 0.125
    y = brentq(lambda y: tan(y) - 3 * y, 1.0, 1.5)
    a = 1 - 2 * y / pi
    span = 8 * sin(y) ** 3 / (3 * pi * y * (3 + h))
    return dict(
        c=c, d=d, h=h, x=x, delay_tau=-log(x), a=a, span=span, risk=(d - c * h) * span
    )


def two(a):
    h = surrogate()["h"]
    k = np.array([1.0, 3.0]) * pi / 2
    return np.dot([1.0, -h], np.sin(k) / k * np.sinc(k * (1 - a) / pi))


def point(a):
    return sum(
        weight * min(1.0, (1 - u) / (1 - a))
        for u, weight in [(0.31, 0.875), (0.95, 0.125)]
    )


def cases():
    items = {
        "left": (0.16, 0.009),
        "reverse": (0.99, 0.009 * 0.716),
        "base": (0.0, 0.009),
    }
    for tag, projection in [("two", two), ("three", moment), ("point", point)]:
        items[tag] = (0.99, 0.009 * projection(0.16) / projection(0.99))
    # Adversarial flat pair for the old two-point rule and two gradient-restricted
    # profiles. Delay and power are revealed after the code is computed.
    for a in [0.32, 0.5, 0.58, 0.8, 0.95]:
        items["point" + str(a)] = (a, 0.009 * point(0.0) / point(a))
    return items


def solve(job):
    n, power, name, a, peak = job
    assert abs(n * a - round(n * a)) < 1e-9 and 0 < peak <= 0.009
    rows = scan.run_case(
        n,
        2e-10,
        name,
        TIMES,
        profile=lambda x: peak * np.minimum(1.0, (1 - x) / (1 - a)),
        power=power,
        nominal_only=True,
    )
    return [
        dict(
            n=n,
            power=power,
            name=name,
            a=a,
            peak=peak,
            delay_tau=t,
            threshold_us=1000 * r[0],
        )
        for t, r in zip(TIMES, rows, strict=True)
    ]


def run():
    print(surrogate())
    jobs = [
        (n, p, name, a, b)
        for n in (100, 200, 400)
        for p in POWERS
        for name, (a, b) in cases().items()
        if n == 100
        or (
            p == 1.9 and name in ("left", "reverse", "two", "three", "base", "point0.5")
        )
    ]
    with (HERE / "challengers.csv").open("w", newline="") as f, ProcessPoolExecutor(
        max_workers=4
    ) as pool:
        for i, rows in enumerate(pool.map(solve, jobs)):
            if i == 0:
                out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                out.writeheader()
            out.writerows(rows)
            f.flush()
            print(i + 1, jobs[i], flush=True)


if __name__ == "__main__":
    run()

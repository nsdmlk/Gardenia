"""Equal-code stress tests with the moving PDE solver from study 17."""

import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "paper3" / "17-delay"))
import scan  # noqa: E402

COEFF = np.array([1.0, -0.061, 0.014])
FREQ = np.array([1.0, 3.0, 5.0]) * np.pi / 2
# Each term is (fraction of peak, plateau end). No assumed profile interpolation.
SHAPES = {
    "triangle": [(1.0, 0.0)],
    "p20": [(1.0, 0.2)],
    "p40": [(1.0, 0.4)],
    "p50": [(1.0, 0.5)],
    "p58": [(1.0, 0.58)],
    "p70": [(1.0, 0.7)],
    "p80": [(1.0, 0.8)],
    "p95": [(1.0, 0.95)],
    "p99": [(1.0, 0.99)],
    "mix1": [(0.7, 0.12), (0.3, 0.70)],
    "mix2": [(0.4, 0.0), (0.6, 0.96)],
    "mix3": [(0.2, 0.2), (0.4, 0.4), (0.4, 0.6)],
}
TIMES = np.array(
    [
        0.0,
        0.025,
        0.075,
        0.125,
        0.20,
        0.25,
        0.30,
        0.375,
        0.5,
        1.0,
        2.0,
        5.0,
        49.0 / scan.TAU,
    ]
)
POWERS = [1.881, 1.9, 1.919]


def moment(a):
    """Unnormalised integral of the three-mode weight against p_a."""
    return float(COEFF @ (np.sin(FREQ) / FREQ * np.sinc((1 - a) * FREQ / np.pi)))


def params(name):
    terms = SHAPES[name]
    peak = 0.009 * moment(0) / sum(frac * moment(a) for frac, a in terms)
    slope = peak * 2000 / (scan.U + 0.003) * sum(frac / (1 - a) for frac, a in terms)
    return peak, slope


def compute(job):
    n, power, name = job
    peak, slope = params(name)
    terms = SHAPES[name]
    assert all(abs(n * a - round(n * a)) < 1e-10 for _, a in terms)

    def shape(x):
        return peak * sum(
            frac * np.minimum(1.0, (1 - x) / (1 - a)) for frac, a in terms
        )

    rows = scan.run_case(
        n, 2e-10, name, TIMES, profile=shape, power=power, nominal_only=True
    )
    return [
        dict(
            n=n,
            power=power,
            shape=name,
            peak=peak,
            slope_per_m=slope,
            delay_tau=t,
            delay_us=1000 * t * scan.TAU,
            threshold_us=1000 * r[0],
        )
        for t, r in zip(TIMES, rows, strict=True)
    ]


def run():
    jobs = [(100, p, k) for p in POWERS for k in SHAPES]
    jobs += [
        (n, p, k)
        for n in (200, 400)
        for p in (1.881, 1.919)
        for k in ("triangle", "p58", "p99")
    ]
    with ProcessPoolExecutor(max_workers=4) as pool, (HERE / "motion.csv").open(
        "w", newline=""
    ) as f:
        for j, rows in enumerate(pool.map(compute, jobs)):
            if j == 0:
                w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                w.writeheader()
            w.writerows(rows)
            f.flush()
            print(j + 1, jobs[j], flush=True)


if __name__ == "__main__":
    run()

"""Independent Paper 4 questions, with the moving-boundary solver of study 17."""
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
from core import Measure, matched_peak, reversal_bound, worst_pair_excess

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"paper3"/"17-delay"))
import scan

POWER = 1.9
TIMES = np.array([0., .125, .25, .375, .5, 1., 2.])
MEASURES = {"mean": Measure(), "tilt_05": Measure(.5), "tilt_1": Measure(1),
            "mode": Measure(mode=1)}
# Exploratory pairs, frozen before the mesh refinements.
REVERSALS = {0.58: .006075, .95: .005585}


def physical_slope(a, peak):
    return 2000*peak/((scan.U+.003)*(1-a))


def solve(job):
    n, a, peak = job
    shape = lambda u: peak*np.minimum(1., (1-u)/(1-a))
    assert abs(n*a-round(n*a))<1e-10
    result = scan.run_case(n, 2e-10, "plateau", TIMES, profile=shape,
                           power=POWER, nominal_only=True)
    return 1000*np.array([r[0] for r in result])  # ms to microseconds


def write(name, rows):
    with (HERE/name).open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    cases = [(name, a, matched_peak(mu, a)) for a in (.5, .95)
             for name, mu in MEASURES.items()]
    cases += [("reversal", a, peak) for a, peak in REVERSALS.items()]
    jobs = [(n, a, peak) for n in (100, 200, 400)
            for _, a, peak in [("base", 0., .009), *cases]]
    with ProcessPoolExecutor(max_workers=4) as pool:
        values = dict(zip(jobs, pool.map(solve, jobs), strict=True))
    rows, summary = [], []
    for n in (100, 200, 400):
        left = values[n, 0., .009]
        for name, a, peak in cases:
            right = values[n, a, peak]
            slope = physical_slope(a, peak)
            group = "gradient" if slope <= 1.8 else "wide_only"
            error = 100*worst_pair_excess(left, right)
            reversal = 100*reversal_bound(left, right)
            if name in MEASURES:
                mu = MEASURES[name]
                assert abs(.009*mu.plateau(0)-peak*mu.plateau(a))<1e-16
            for i, ratio in enumerate(TIMES):
                rows.append(dict(n=n, name=name, group=group, a=a, peak=peak,
                                 slope_per_m=slope, power=POWER, delay_tau=ratio,
                                 delay_us=ratio*scan.TAU*1000, left_us=left[i],
                                 right_us=right[i], excess_pct=error[i]))
            summary.append(dict(n=n, name=name, group=group, a=a, peak=peak,
                                max_pair_pct=max(error), reversal_pct=reversal,
                                first_signed_us=right[0]-left[0],
                                at_0375_signed_us=right[3]-left[3]))
            if n==400:
                print(name, a, group, "pair %",round(max(error),7),
                      "reversal %",round(reversal,7))
    write("pairs.csv", rows)
    write("summary.csv", summary)


if __name__ == "__main__":
    main()

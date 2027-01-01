"""Refine a bounded-gradient challenger and the old two-atom counterexample."""

import csv
from concurrent.futures import ProcessPoolExecutor
from minimax import HERE, solve


def jobs():
    for n in (100, 200, 400):
        for name, a, peak in [
            ("base", 0.0, 0.009),
            ("gradient", 0.58, 0.009 * 0.6755),
            ("wide", 0.99, 0.009 * 0.716),
            ("left", 0.16, 0.009),
            (
                "point0.32",
                0.32,
                0.009 * (0.875 * 0.69 + 0.125 * 0.05) / (0.875 + 0.125 * 0.05 / 0.68),
            ),
        ]:
            yield n, 1.919, name, a, peak


if __name__ == "__main__":
    with (HERE / "reversal.csv").open("w", newline="") as f, ProcessPoolExecutor(
        max_workers=4
    ) as pool:
        for i, rows in enumerate(pool.map(solve, jobs())):
            if i == 0:
                out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                out.writeheader()
            out.writerows(rows)
            f.flush()
            print(i + 1, rows[0]["name"], flush=True)

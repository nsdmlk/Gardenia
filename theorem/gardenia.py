"""Apply the mathematical model to the unmodified Cycle 1 times in milliseconds."""

import csv
from fractions import Fraction as Q
from pathlib import Path

from .order import Matrix, merge, optimize

SOURCE = Path(__file__).resolve().parents[1] / "src/gardenia/data/table2.csv"
CHANNELS = ("A0", "B0", "A1", "B1", "A2", "B2")


def load() -> tuple[Matrix, Matrix]:
    cells = {}
    with SOURCE.open(encoding="utf-8", newline="") as stream:
        for line in csv.DictReader(stream):
            key = tuple(Q(line[k]) for k in ("delay_seconds", "w0_m", "offset_m"))
            if key in cells:
                raise ValueError(f"Duplicate observation at {key}")
            cells[key] = tuple(1000 * Q(line[f"t{s}_pub_seconds"]) for s in "AB")
    widths = sorted({w for _, w, _ in cells})
    if len(widths) != 10 or len(cells) != 60:
        raise ValueError("Expected ten widths, two activation times and three offsets")

    def series(delay: int) -> Matrix:
        return tuple(
            tuple(v for j in range(3) for v in cells[delay, w, Q(j, 100)])
            for w in widths
        )

    return series(0), series(2)


def main() -> None:
    x, y = load()
    optimum = optimize(x, y, 0, 2000)
    # All inputs in Table 2 are integral milliseconds. Optimal bounds
    # and offsets are therefore multiples of a quarter millisecond.
    print(
        "Optimal offsets (ms):",
        ", ".join(f"[{float(a):g}, {float(b):g}]" for a, b in optimum.offsets),
    )
    print("offset_ms  radius_ms  order")
    best_c = optimum.offsets[0][0]
    for c in (0, 2000, best_c):
        fit = merge([x, y], [0, c])
        print(
            f"{float(c):9g}  {float(fit.radius):9g}  {''.join('XY'[s] for s, _ in fit.order)}"
        )
    print("One minimax witness (signed changes before clock subtraction, ms)")
    fit = merge([x, y], [0, best_c])
    for (s, i), row in zip(fit.order, fit.fitted):
        for j, value in enumerate(row):
            change = value + s * best_c - (x, y)[s][i][j]
            if change:
                print(f"{'XY'[s]}{i + 1} {CHANNELS[j]} {float(change):+g}")


if __name__ == "__main__":
    main()

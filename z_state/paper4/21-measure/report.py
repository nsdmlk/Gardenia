"""Regenerate comparisons and the figure without resolving the PDE."""

import csv
from collections import defaultdict
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from check_motion import HERE, COEFF, FREQ
from minimax import surrogate


def groups(file):
    cols = defaultdict(dict)
    with (HERE / file).open() as f:
        for r in csv.DictReader(f):
            key = (int(r["n"]), float(r["power"]), float(r["delay_tau"]))
            cols[key][r.get("shape", r.get("name"))] = float(r["threshold_us"])
    return cols


def report():
    print("Two-mode model", surrogate())
    for file in ("motion.csv", "challengers.csv", "reversal.csv"):
        data = groups(file)
        print(file, sum(map(len, data.values())), "thresholds")
        for n, p in sorted(set(k[:2] for k in data)):
            vals = defaultdict(list)
            for (m, q, t), r in data.items():
                if (m, q) != (n, p):
                    continue
                if file == "motion.csv":
                    vals["same code"].append(
                        (100 * (max(r.values()) / min(r.values()) - 1), t)
                    )
                    continue
                for name, y in r.items():
                    if name in ("left", "base"):
                        continue
                    x = r[
                        "base"
                        if name.startswith("point0") or name == "gradient"
                        else "left"
                    ]
                    vals[name].append((100 * (y - x) / min(x, y), t))
            for name, v in vals.items():
                peak, t = max((abs(y), t) for y, t in v)
                print(n, p, name, "max %", round(peak, 8), "at delay/tau", t)
    plot()


def plot():
    data = groups("reversal.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.8, 4.3), layout="constrained")
    u = np.linspace(0, 1, 400)
    wt = COEFF @ np.cos(np.outer(FREQ, u))
    a.plot(
        u,
        wt / (2 / np.pi * (1 + 0.061 / 3 + 0.014 / 5)),
        color="#007769",
        lw=2.6,
        label="Мера №21",
    )
    a.plot(
        u,
        np.pi / 2 * np.cos(np.pi * u / 2),
        "--",
        color="#bb5522",
        lw=1.7,
        label="Первая мода",
    )
    a.axhline(1, color="#536078", ls=":", label="Обычное среднее")
    a.set(
        xlabel="Радиус от центра к краю, u",
        ylabel="Плотность меры",
        xlim=(0, 1),
        ylim=(0, 1.7),
    )
    a.set_title("A   Что сохраняет координата", loc="left", weight="bold")
    b.axhline(0, color="#526073", lw=0.9)
    for left, right, label, c, mark in [
        ("left", "wide", "Широкий класс", "#007769", "o"),
        ("base", "gradient", "Градиент ≤ 1,8 м⁻¹", "#bb5522", "s"),
    ]:
        xy = [
            (t, 100 * (r[right] - r[left]) / min(r[left], r[right]))
            for (n, p, t), r in sorted(data.items())
            if n == 400 and t <= 1
        ]
        b.plot(*zip(*xy), marker=mark, color=c, lw=1.8, ms=4, label=label)
    b.axhspan(-0.01, 0.01, color="#dedfe5", alpha=0.45, zorder=-2)
    b.set(
        xlim=(-0.02, 1.02),
        ylim=(-0.043, 0.043),
        xlabel="Задержка в единицах τ₀",
        ylabel="Разность порогов B и A, % от меньшего",
    )
    b.set_title("B   Две пары со сменой порядка", loc="left", weight="bold")
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(alpha=0.16)
        ax.legend(
            loc="lower left" if ax is a else "lower right", fontsize=9, framealpha=0.95
        )
    fig.savefig(HERE / "measure21.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    report()

"""Rebuild the discrete profiles of the exact Cycle 1 direction thresholds."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .cycle1_repair import direction_profile
from .gardenia import load


def draw():
    x, y = load()
    ink, muted = "#122d42", "#445f73"
    orange, green, blue = "#ab411c", "#007662", "#235cab"
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.hashsalt": "cycle1-clock"})
    fig, axes = plt.subplots(1, 2, figsize=(11.7, 4.95))
    fig.subplots_adjust(left=.063, right=.972, top=.685, bottom=.245, wspace=.185)
    fig.text(.038, .926, "Какой допуск нужен для каждого порядка ширин?", color=ink,
             fontsize=17, weight="bold")
    fig.text(.038, .855, "120 времён подавления ECCD  ·  6 каналов  ·  единый сдвиг от 0 до 2 с",
             fontsize=11, color=muted)
    for axis, relative in zip(axes, [False, True]):
        vals = [float(r.radius) * (100 if relative else 1)
                for r in direction_profile(x, y, relative=relative)]
        colors = [orange] + [blue]*9 + [green]
        axis.set_xlim(-.68, 10.68)
        axis.set_ylim(0, .955 if relative else 335)
        axis.set_axisbelow(True)
        axis.spines[:].set_visible(False)
        axis.tick_params(length=0, pad=7, labelsize=9, colors=muted)
        axis.set_xticks(range(11))
        axis.set_yticks([0, .2, .4, .6, .8] if relative else [0, 75, 150, 225, 300])
        if relative:
            axis.set_yticklabels(["0", "0,2", "0,4", "0,6", "0,8"])
        axis.grid(axis="y", color="#dce4ea", linewidth=.85)
        axis.vlines(range(11), 0, vals, lw=2.8, color=colors, alpha=.55)
        axis.scatter(range(11), vals, c=colors, s=57, zorder=3, edgecolors="white", lw=.85)
        axis.set_title("Относительный допуск, %" if relative else "Абсолютный допуск, мс",
                       loc="left", pad=10, color=ink, fontsize=12, weight="bold")
        for i in (0, 1, 10):
            value = f"{vals[i]:.3f}" if relative else f"{vals[i]:g}"
            axis.annotate(value.replace(".", ","), (i, vals[i]), xytext=(0, 10),
                          textcoords="offset points", ha="center", weight="bold",
                          color=colors[i], fontsize=9)
    fig.text(.5, .108, r"Число ширин, для которых $X_i$ предшествует $Y_i$ в общем порядке",
             color=ink, ha="center", fontsize=11)
    fig.text(.038, .025, r"0  ·  $Y_i$ перед $X_i$ в каждой паре", fontsize=10,
             color=orange, weight="bold")
    fig.text(.5, .025, "1–9  ·  смешанный порядок", fontsize=10, color=blue,
             ha="center", weight="bold")
    fig.text(.962, .025, r"10  ·  $X_i$ перед $Y_i$ в каждой паре", fontsize=10, color=green,
             ha="right", weight="bold")
    return fig


if __name__ == "__main__":
    path = Path(__file__).with_name("directions.svg")
    draw().savefig(path, metadata={"Date": None})
    # Matplotlib inserts trailing spaces inside multiline path data.
    lines = path.read_text(encoding="utf-8").splitlines()
    path.write_text("\n".join(line.rstrip() for line in lines) + "\n", encoding="utf-8")

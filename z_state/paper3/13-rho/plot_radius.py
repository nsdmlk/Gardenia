"""Plot the adverse family and threshold margin from moving_results.txt."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter

from moving_check import K, shape

folder = Path(__file__).resolve().parent
lines = (folder / "moving_results.txt").read_text().splitlines()
points = np.array([row.split() for row in lines if row.startswith("0.")], dtype=float)
blue, red, ink, teal = "#22568c", "#b94121", "#17324b", "#087565"
plt.rcParams.update(
    {
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#8a9bab",
        "xtick.color": ink,
        "ytick.color": ink,
        "font.size": 10,
    }
)
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.25), layout="constrained")
for panel in (ax, bx):
    panel.spines[["right", "top"]].set_visible(False)
    panel.grid(axis="y", color="#dce4ea", linewidth=0.7)
    panel.set_axisbelow(True)
    panel.xaxis.set_major_formatter(
        FuncFormatter(lambda x, _: f"{x:g}".replace(".", ","))
    )
    panel.yaxis.set_major_formatter(
        FuncFormatter(lambda y, _: f"{y:g}".replace(".", ","))
    )
u = np.linspace(0, 1, 1001)
loss = 100 * (np.cos(K * u) - shape(u, 0.036, 1.0e-5))
ax.fill_between(u, 0, loss, color=blue, alpha=0.11)
ax.plot(u, loss, color=blue, lw=2.3)
ax.set(
    xlim=(0, 1),
    ylim=(0, 4.2),
    xlabel="От центра острова до края,  2s / W₀",
    ylabel="Снижение относительно косинуса, % пика",
)
ax.set_title(
    "А   Как меняется профиль при ρ = 3,60%",
    loc="left",
    weight="bold",
    pad=14,
    fontsize=12,
)
ax.text(0.44, 3.79, "3,60%", color=blue, ha="center", weight="bold")
ax.text(0.50, 0.87, "Пик и температура на краю\nсохранены", ha="center", color=blue)
bx.set_title(
    "Б   Запас до ошибки в одном опыте", loc="left", weight="bold", pad=14, fontsize=12
)
bx.axvspan(3.55, 3.562, color=teal, alpha=0.095)
bx.axvspan(3.60, 3.61, color=red, alpha=0.085)
bx.axhline(0, color=ink, lw=1)
bx.axvline(3.562, color=teal, ls="--", lw=1.1)
bx.axvline(3.6, color=red, ls="--", lw=1.1)
region = points[(points[:, 0] >= 0.0355) & (points[:, 0] <= 0.0361)]
bx.plot(
    100 * region[:, 0],
    1e4 * (region[:, 2] - 0.23021),
    color=blue,
    marker="o",
    ms=4.8,
    lw=1.7,
)
root = 100 * float(
    next(row.split()[2] for row in lines if row.startswith("1024 1e-05"))
)
bx.scatter(root, 0, color=red, s=40, zorder=5)
bx.annotate(
    "≈ 3,588%",
    xy=(root, 0),
    xytext=(3.582, 1.15),
    color=red,
    weight="bold",
    arrowprops={"arrowstyle": "->", "color": red},
    ha="center",
)
bx.set(
    xlim=(3.55, 3.61),
    ylim=(-1.4, 2.45),
    xticks=[3.55, 3.562, 3.58, 3.60, 3.61],
    xlabel="Допуск на форму ρ, % пика",
    ylabel="D с худшим шумом минус порог, 10⁻⁴ п. п.",
)
bx.text(3.563, -1.18, "Граница гарантии", color=teal, fontsize=9)
bx.text(3.599, 2.07, "Контрпример", ha="right", color=red, fontsize=9)
fig.savefig(folder / "radius.png", dpi=155)

"""Plot the exact piecewise-linear radius for the monotone Cycle 1 table."""

from fractions import Fraction as Q
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from .gardenia import load
from .order import merge, optimize


def vertices(x, y, a, b):
    """On any span between tent centres, only three affine lines can dominate."""
    for chain in (x, y):
        if any(v > w for r, s in zip(chain, chain[1:]) for v, w in zip(r, s)):
            raise ValueError("This illustration uses Theorem A")
    pairs = []
    for row in y:
        for ref in x:
            delta = [u - v for u, v in zip(row, ref)]
            pairs.append((min(delta), max(delta)))
    centres = sorted(
        {a, b} | {(lo + hi) / 2 for lo, hi in pairs if 2 * a < lo + hi < 2 * b}
    )
    points = set(centres)
    for u, v in zip(centres, centres[1:]):
        # At c in (u,v), the upper envelope of twice the error is
        # max(0, c-left, right-c), omitting missing slopes.
        left = min((lo for lo, hi in pairs if lo + hi >= 2 * v), default=None)
        right = max((hi for lo, hi in pairs if lo + hi <= 2 * u), default=None)
        candidates = [left, right]
        if left is not None and right is not None:
            candidates.append((left + right) / 2)
        points.update(q for q in candidates if q is not None and u < q < v)
    for c in sorted(points):
        e = max(max(0, min(c - lo, hi - c)) for lo, hi in pairs) / Q(2)
        assert e == merge([x, y], [0, c]).radius
        yield float(c), float(e)


def main():
    x, y = load()
    result = optimize(x, y, 0, 2000)
    c0, e0 = float(result.offsets[0][0]), float(result.radius)
    assert (c0, e0) == (947.5, 51.75)
    navy, blue, red, grey = "#152f48", "#146491", "#bc421e", "#405a70"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": navy,
            "axes.labelcolor": navy,
            "axes.edgecolor": "#adc0d0",
            "xtick.color": grey,
            "ytick.color": grey,
            "svg.hashsalt": "gardenia",
        }
    )
    fig, axes = plt.subplots(
        1, 2, figsize=(11, 4.2), gridspec_kw={"width_ratios": [1.3, 1]}
    )
    fig.subplots_adjust(left=0.075, right=0.97, bottom=0.19, top=0.82, wspace=0.22)
    for ax, title, start, stop in zip(
        axes,
        ["A   Все допустимые сдвиги", "B   Окрестность минимума"],
        (0, 840),
        (2000, 1060),
    ):
        cs, es = zip(*vertices(x, y, Q(start), Q(stop)))
        ax.set_title(title, fontsize=12, color=navy, weight="bold", loc="left", pad=15)
        ax.set_xlabel("Вычитаемый сдвиг c, мс", labelpad=8)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.grid(axis="y", color="#dee7ee", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.set_xlim(start, stop)
        ax.plot(cs, es, color=blue, linewidth=2.4)
        ax.scatter(c0, e0, s=54, color=red, edgecolor="white", linewidth=1.3, zorder=5)
    a, b = axes
    a.set_ylabel("Минимальная поправка e*(c), мс", labelpad=9)
    a.set_ylim(0, 580)
    a.axvspan(840, 1060, color="#e3f1f8", zorder=0)
    a.set_xticks([0, 500, 1000, 1500, 2000])
    a.text(28, 535, "525,5", va="bottom", color=grey)
    a.text(1970, 85, "101", ha="right", va="top", color=grey)
    a.text(c0, 10, "51,75", color=red, ha="center", weight="bold")
    b.set_ylim(42, 114)
    b.set_xticks([850, 900, 947.5, 1000, 1050], ["850", "900", "947,5", "1000", "1050"])
    b.set_yticks([50, 70, 90, 110])
    b.vlines(c0, 42, e0, linestyles="dashed", color=red, linewidth=1)
    b.text(c0, 82, "51,75 мс", color=red, weight="bold", fontsize=14, ha="center")
    b.text(c0, 76, "при c = 947,5 мс", ha="center", color=grey)
    b.text(850, 66, r"$Y_6, X_7$", color=blue, fontsize=11)
    b.text(1050, 66, r"$Y_{10}, X_{10}$", color=blue, fontsize=11, ha="right")
    fig.savefig(Path(__file__).with_name("radius.svg"), metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    main()

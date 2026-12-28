"""Publication-sized plots from saved tables. All contrasts are in percent."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
from data008 import FILES, HERE, Trace, rows, T_ON, T_OFF

navy, green, rust, grey = "#153c54", "#008271", "#b34727", "#59707c"
styles = [(navy, "o", "EPS"), (rust, "s", "Диссертация")]
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titleweight": "bold",
        "axes.titlesize": 11,
        "axes.labelcolor": navy,
        "text.color": navy,
        "axes.titlecolor": navy,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#a8beca",
        "xtick.color": grey,
        "ytick.color": grey,
        "legend.frameon": False,
    }
)


def setup(ax):
    for a in ax.ravel():
        a.set_axisbelow(True)
        a.yaxis.grid(True, color="#dbe6ea", linewidth=0.7)
        a.tick_params(length=0, pad=6)
        for axis in (a.xaxis, a.yaxis):
            axis.set_major_formatter(
                FuncFormatter(lambda x, pos: f"{x:g}".replace(".", ","))
            )


def panel():
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8))
    fig.subplots_adjust(
        left=0.08, right=0.97, wspace=0.23, bottom=0.14, top=0.84, hspace=0.47
    )
    fig.text(
        0.06,
        0.94,
        "TEXTOR-008    /    Один коэффициент для двух переходов",
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.06,
        0.896,
        "Верхний ряд — ширина с графиков. Нижний ряд — контраст и расчёт с одной парой параметров для обеих публикаций.",
        fontsize=10,
    )
    setup(axes)
    witness = [r for r in rows("witness.csv") if r["n"] == "24"]
    for j, edge in enumerate(("on", "off")):
        upper, lower = axes[:, j]
        times = [T_ON, T_OFF][j]
        t = np.linspace(0.0, times[-1], 401)
        for name, (color, mark, label) in zip(FILES, styles):
            tr = Trace(name)
            upper.plot(t, 1000 * tr("w" + edge, t), color=color, lw=1.6, label=label)
            lower.plot(t, 100 * tr(edge, t), color=color, lw=1.5)
            w = [r for r in witness if r["source"] == name and r["edge"] == edge]
            model = np.array([float(r["pred_pct"]) for r in w])
            lower.plot(
                times,
                model,
                marker=mark,
                color=color,
                lw=1.35,
                ls="--",
                mfc="white",
                ms=4,
                label="Расчёт по " + ("рис. 9-3" if name == "thesis" else "EPS"),
            )
        for a in [upper, lower]:
            a.set_xlim(-0.25, times[-1] + 0.25)
            a.set_xticks(np.arange(0, times[-1] + 0.1, 4 - j * 2))
        upper.set_title(
            ["A    После включения ECRH", "Б    После выключения ECRH"][j],
            loc="left",
            pad=11,
        )
        lower.set_title(["В    Нагрев", "Г    Охлаждение"][j], loc="left", pad=11)
        upper.set_ylabel("Полная ширина, мм")
        lower.set_ylabel("Контраст, %")
        lower.set_xlabel("Время после переключения, мс")
        upper.legend(loc="lower right" if j else "upper right", fontsize=9)
        lower.legend(loc="lower right" if j == 0 else "upper right", fontsize=9)
    fig.text(
        0.06,
        0.043,
        "Сплошные линии — оцифровки. Штрихи и маркеры — расчёт в кадрах через 2 мс. Линии между маркерами служат ориентиром.",
        fontsize=9,
        color=grey,
    )
    fig.savefig(HERE / "transitions.png", dpi=170)
    plt.close(fig)


def profile():
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.85))
    fig.subplots_adjust(left=0.08, right=0.97, wspace=0.2, bottom=0.22, top=0.74)
    fig.text(
        0.06,
        0.91,
        "Где нагрев и охлаждение допускают общий D?",
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.06,
        0.837,
        "Сравнение по максимальной ошибке в кадрах. Для каждого D амплитуда нагрева определяется заново.",
        fontsize=10,
    )
    setup(axes)
    data = rows("profiles.csv")
    for a, name, sty in zip(axes, FILES, styles):
        group = [r for r in data if r["case"] == "main" and r["source"] == name]
        d, e, f = np.array(
            [[float(r[k]) for k in ("D", "e_on_pp", "e_off_pp")] for r in group]
        ).T
        ok = np.maximum(e, f) <= 2
        a.axvspan(d[ok].min(), d[ok].max(), color="#c8eae4", alpha=0.85)
        a.plot(d, e, color=navy, lw=2, label="Нагрев")
        a.plot(d, f, color=rust, lw=2, label="Спад")
        a.axhline(2, ls="--", color=green, lw=1.2)
        a.set(xlim=(0.05, 0.85), ylim=(0, 6), xlabel="Температуропроводность D, м²/с")
        a.set_title(sty[-1], loc="left", pad=10)
        a.legend(loc="upper center", ncol=2, fontsize=9)
    axes[0].set_ylabel("Максимальная ошибка, п.п.")
    fig.text(
        0.06,
        0.055,
        "Цветная полоса — пересечение на сетке при условном допуске 2 п.п. Фон задан по участку до нагрева. Пик спада берётся с графика.",
        fontsize=9,
        color=grey,
    )
    fig.savefig(HERE / "common_D.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    panel()
    profile()

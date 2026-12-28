"""Figures from the saved synthetic and digitized results."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
from common import read, ROOT, Trace
from distinguish import gauss_profile

navy, teal, red, muted = "#17354d", "#00836d", "#bd4829", "#526777"
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.labelcolor": navy,
        "text.color": navy,
        "axes.titlecolor": navy,
        "axes.titleweight": "bold",
        "axes.titlesize": 11,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.edgecolor": "#c3d3db",
        "xtick.color": muted,
        "ytick.color": muted,
        "legend.frameon": False,
    }
)


def panels(title, caption, margin=0.075):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.65))
    fig.subplots_adjust(left=margin, right=0.975, bottom=0.17, top=0.72, wspace=0.27)
    fig.text(0.036, 0.92, title, fontsize=15, fontweight="bold")
    fig.text(0.036, 0.845, caption, fontsize=10, color=muted)
    for a in ax:
        a.set_axisbelow(True)
        a.yaxis.grid(color="#dfe8ec")
        a.tick_params(length=0, pad=6)
        for b in (a.xaxis, a.yaxis):
            b.set_major_formatter(
                FuncFormatter(lambda v, _: f"{v:g}".replace(".", ","))
            )
    return fig, ax


def vector(rows, key):
    return np.array([float(x[key]) for x in rows])


def finish(fig, name):
    fig.savefig(ROOT / name, dpi=160)
    plt.close(fig)


def pair():
    fig, (left, r) = panels(
        "Два разных профиля дают почти одинаковый сигнал в центре",
        "Синтетическая пара  •  ширина по EPS  •  одинаковая начальная добавка 8 п.п.  •  окно 2 мс",
    )
    z = np.linspace(0, 1, 301)
    w = Trace("EPS")("woff", 0)
    left.set_title("А   Перед выключением нагрева", loc="left", pad=10)
    for y, name, c, d in [
        (8 * (1 - z), "Постоянный D", navy, "-"),
        (8 * gauss_profile(z, w), "Рост D на 30% после отключения", red, "--"),
    ]:
        left.plot(z, y, color=c, lw=2, ls=d, label=name)
    left.vlines(0.5, 4, 8 * gauss_profile(0.5, w), color=teal, lw=3)
    left.text(0.57, 5.48, "1,55 п.п.", color=teal, fontweight="bold")
    left.set(
        xlim=(0, 1),
        ylim=(0, 9.6),
        xlabel="От центра к границе,  2|x| / W",
        ylabel="Добавка к контрасту, п.п.",
    )
    left.legend(loc="upper right", fontsize=8.3)
    r.set_title("Б   Разность сигналов после отключения", loc="left", pad=10)
    tab = [
        x
        for x in read("pair_signals.csv")
        if x["source"] == "EPS" and x["frame_ms"] == "2.0"
    ]
    t = vector(tab, "t_ms")
    r.axhspan(-0.2, 0.2, color="#e6eef3")
    r.axhline(0, lw=0.8, c=muted)
    r.plot(t, vector(tab, "difference_pp"), marker="o", c=red, lw=2)
    r.text(9.9, 0.14, "±0,2 п.п.  •  одно σ шума", color=muted, ha="right", fontsize=9)
    r.set(
        xlabel="Время от выключения, мс",
        ylabel="Скачок минус постоянный D, п.п.",
        ylim=(-0.32, 0.32),
        xticks=t,
    )
    finish(fig, "pair.png")


def sensitivity():
    fig, (left, r) = panels(
        "Ошибки привязки окна и неизвестная форма профиля",
        "Синтетические сигналы  •  ширина по EPS  •  σ = 0,2 п.п.  •  2 000 реализаций на точку",
    )
    left.set_title("А   Ложные тревоги при постоянном D", loc="left", pad=10)
    for method, label, c in [
        ("fixed", "Сдвиг принят равным нулю", red),
        ("profile", "Сдвиг подбирается", teal),
    ]:
        v = [
            x
            for x in read("false_alarm.csv")
            if x["source"] == "EPS" and x["method"] == method and x["sigma"] == "0.2"
        ]
        left.plot(
            vector(v, "true_shift"),
            100 * vector(v, "flag"),
            marker="o",
            lw=2,
            color=c,
            label=label,
        )
    left.set(
        xlabel="Истинный сдвиг окна, мс",
        ylabel="Ложные срабатывания, %",
        xticks=[-1, -0.5, 0, 0.5, 1],
        ylim=(0, 105),
    )
    left.legend(loc="upper center", fontsize=8.7)
    r.set_title("Б   Обнаружение роста D при нулевом сдвиге", loc="left", pad=10)
    for name, label, c in [
        ("power", "Форма задана", navy),
        ("extended", "Выбор из двух форм", red),
    ]:
        v = [
            x
            for x in read(name + ".csv")
            if x["source"] == "EPS"
            and 1 < float(x["ratio"]) <= 2
            and (
                x.get("case") == "reference"
                or (
                    x.get("method") == "profile"
                    and x.get("sigma") == "0.2"
                    and x.get("true_shift") == "0.0"
                )
            )
        ]
        r.plot(
            (vector(v, "ratio") - 1) * 100,
            100 * vector(v, "success"),
            marker="o",
            color=c,
            lw=2,
            label=label,
        )
    r.axhline(80, color=muted, lw=1, ls="--")
    r.set(xlabel="Заданный рост D, %", ylabel="Верное обнаружение, %", ylim=(0, 105))
    r.legend(loc="lower right", fontsize=9)
    finish(fig, "sensitivity.png")


def compare():
    fig, (left, r) = panels(
        "Проверка моделей на пропущенных метках времени",
        "Обе оцифровки  •  ошибка RMSE в процентных пунктах  •  левее — точнее",
        margin=0.183,
    )
    for a, kind, title in [
        (left, "fixed", "А   Окно закреплено"),
        (r, "fit", "Б   Сдвиг подбирается"),
    ]:
        v = [x for x in read("summary.csv") if x["timing"] == kind]
        t = np.arange(len(v))[::-1]
        a.set_title(title, loc="left", pad=10)
        a.hlines(t, vector(v, "fit_pp"), vector(v, "skipped_pp"), color="#acc2ca", lw=2)
        for key, c, label, m in [
            ("fit_pp", navy, "Подбор", "o"),
            ("skipped_pp", red, "Пропущенные метки", "D"),
        ]:
            a.scatter(vector(v, key), t, c=c, label=label, marker=m, s=38, zorder=2)
        a.set(
            xlim=(0.65, 1.31),
            ylim=(-0.6, 5.7),
            yticks=t,
            xticks=np.arange(0.7, 1.31, 0.1),
        )
        a.set_yticklabels(
            [
                "Постоянный D",
                "D(W)",
                "Скачок",
                "Память Z",
                "D(W) и скачок",
                "D(W) и память Z",
            ]
            if a is left
            else []
        )
    fig.legend(
        *left.get_legend_handles_labels(),
        loc="lower center",
        ncol=2,
        bbox_to_anchor=(0.54, 0.005),
    )
    finish(fig, "models.png")


if __name__ == "__main__":
    pair()
    sensitivity()
    compare()

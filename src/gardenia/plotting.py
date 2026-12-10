"""Headless plotting of synthetic trajectories."""

from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from gardenia.solvers import SolveResult


def plot_trajectories(results: dict[str, SolveResult], path: Path, title="Синтетический тест") -> None:
    figure = Figure(figsize=(8, 5), layout="constrained")
    FigureCanvasAgg(figure)
    axis = figure.subplots()
    for name, result in results.items():
        line, = axis.plot(result.s, result.w_m, label=f"{name} ({result.status})")
        if result.stop_s is not None:
            axis.scatter([result.stop_s], [result.w_m[-1]], color=line.get_color(), zorder=3)
    threshold = results["A"].settings.w_stop_m
    axis.axhline(threshold, linestyle="--", color="grey", label="Порог остановки")
    axis.set(
        title=title,
        xlabel="Нормированное время s (безразм.)",
        ylabel="w (м)",
    )
    axis.grid(alpha=0.2)
    axis.legend()
    figure.savefig(path, dpi=160)

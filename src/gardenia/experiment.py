"""Scalar-model runs and convergence sweeps with optional analytical evidence."""

import csv
from dataclasses import asdict, replace
from datetime import datetime, timezone
from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess

import numpy as np
import yaml

from gardenia.config import ExperimentConfig
from gardenia.metrics import pair_metrics, result_metrics
from gardenia.plotting import plot_trajectories
from gardenia.solvers import solve
from gardenia.validation import finite_real, positive_real


def write_json(path: Path, value: dict) -> None:
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def metadata() -> dict:
    # Use the package checkout rather than the caller's working directory.
    checkout = Path(__file__).resolve().parents[2]
    commit = None
    dirty = None
    try:
        git = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=checkout, capture_output=True, text=True, timeout=5,
        )
        if git.returncode == 0:
            commit = git.stdout.strip()
            state = subprocess.run(
                ["git", "status", "--porcelain"], cwd=checkout, capture_output=True, text=True, timeout=5,
            )
            if state.returncode == 0:
                dirty = bool(state.stdout.strip())
    except (OSError, subprocess.TimeoutExpired):
        pass
    return {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(),
        "versions": {name: version(name) for name in ("gardenia", "numpy", "scipy", "matplotlib", "PyYAML")},
        "method": "RK45",
        "git_commit": commit,
        "git_dirty": dirty,
        "run_status": "running",
    }


def prepare_output(config: ExperimentConfig, out: str | Path):
    directory = Path(out)
    directory.mkdir(parents=True, exist_ok=False)
    (directory / "config_resolved.yaml").write_text(
        yaml.safe_dump(config.to_dict(), sort_keys=False, allow_unicode=True), encoding="utf-8",
    )
    info = metadata()
    write_json(directory / "metadata.json", info)
    return directory, info


def evaluate_pair(config: ExperimentConfig):
    models = {name: scenario.build() for name, scenario in config.scenarios.items()}
    results = {name: solve(model, config.solver) for name, model in models.items()}
    references = {name: scenario.build_reference() for name, scenario in config.scenarios.items()}
    exact = {
        name: reference.event(config.solver.w0_m, config.solver.w_stop_m) if reference is not None else None
        for name, reference in references.items()
    }
    reference = None
    if exact["A"] is not None and exact["B"] is not None and exact["B"] > 0:
        reference = positive_real("reference ratio", exact["A"] / exact["B"])
    metrics = {
        "experiment_id": config.experiment_id,
        "kind": config.kind,
        "scenarios": {name: result_metrics(result) for name, result in results.items()},
        **pair_metrics(results["A"], results["B"], reference),
    }
    return references, results, exact, metrics


def run_experiment(config: ExperimentConfig, out: str | Path) -> dict:
    directory, info = prepare_output(config, out)
    _, results, _, metrics = evaluate_pair(config)
    for name, result in results.items():
        np.savetxt(
            directory / f"trajectory_{name}.csv", np.column_stack((result.s, result.w_m)),
            delimiter=",", header="s,w_m", comments="", fmt="%.17g",
        )
    write_json(directory / "metrics.json", metrics)
    plot_trajectories(results, directory / "trajectories.png")
    info["run_status"] = "complete"
    if any(result.status == "solver_failed" for result in results.values()):
        info["run_status"] = "solver_failed"
    info["scenarios"] = {name: result_metrics(result) for name, result in results.items()}
    write_json(directory / "metadata.json", info)
    return metrics


def convergence_settings(base):
    yield "base", None, base
    for field, values in (
        ("rtol", (1e-5, 1e-8, 1e-10)),
        ("atol_m", (1e-7, 1e-10, 1e-12)),
        ("max_step_norm", (0.5, 0.1, 0.05)),
        ("output_points", (21, 201)),
    ):
        for value in values:
            yield field, value, replace(base, **{field: value})
    yield "joint_fine", None, replace(base, rtol=1e-10, atol_m=1e-12, max_step_norm=0.05)


def run_convergence(config: ExperimentConfig, out: str | Path) -> bool:
    directory, info = prepare_output(config, out)
    rows = []
    failures = 0
    for field, value, settings in convergence_settings(config.solver):
        references, results, exact, metrics = evaluate_pair(replace(config, solver=settings))
        for name, result in results.items():
            event_reference = exact[name]
            event_error = None
            if result.stop_s is not None and event_reference is not None and event_reference > 0:
                event_error = finite_real("reference event error", abs(result.stop_s / event_reference - 1))
            reference = references[name]
            trajectory_error = (
                reference.trajectory_error(result.s, result.w_m, settings.w0_m)
                if reference is not None else None
            )
            failures += result.status == "solver_failed"
            rows.append({
                "scenario": name, "model": config.scenarios[name].model,
                "varied_parameter": field, "value": value, **asdict(result.settings),
                "status": result.status, "stop_s": result.stop_s, "nfev": result.nfev,
                "message": result.message, "event_reference_s": event_reference,
                "event_relative_error": event_error, "trajectory_max_error_m": trajectory_error,
                **{key: metrics[key] for key in ("ratio_A_over_B", "ratio_reference", "relative_error", "ratio_unavailable_reason")},
            })
    with (directory / "convergence.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    info.update(run_status="solver_failed" if failures else "complete", attempts=len(rows), failures=failures)
    write_json(directory / "metadata.json", info)
    return failures == 0

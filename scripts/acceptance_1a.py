"""Validate saved acceptance evidence and write its report; never run a solver."""

import argparse
import csv
from dataclasses import asdict
from importlib.metadata import version
import json
import math
import os
from pathlib import Path
import platform
import subprocess

import numpy as np

from gardenia.config import load_config
from gardenia.experiment import convergence_settings

ROOT = Path(__file__).resolve().parents[1]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    def invalid(value):
        raise ValueError(f"Invalid JSON constant: {value}")
    return json.loads(path.read_text(), parse_constant=invalid)


def verify(directory, ci_url=None):
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    state = subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True)
    require(not state.strip(), "Acceptance requires a clean checkout")
    require(platform.python_version_tuple()[:2] == ("3", "12"), "Python 3.12 required")
    versions = {name: version(name) for name in ("gardenia", "numpy", "scipy", "matplotlib", "PyYAML")}
    summaries = []
    for label, config_file in (("linear", "synthetic_pair.yaml"), ("exponential", "synthetic_exponential.yaml")):
        config = load_config(ROOT / "configs" / config_file)
        base = directory / label
        sweep = directory / f"convergence_{label}"
        for path, expected_files in (
            (base, {"config_resolved.yaml", "trajectory_A.csv", "trajectory_B.csv", "metrics.json", "metadata.json", "trajectories.png"}),
            (sweep, {"config_resolved.yaml", "convergence.csv", "metadata.json"}),
        ):
            require({p.name for p in path.iterdir()} == expected_files, f"Incomplete files: {path}")
            info = read_json(path / "metadata.json")
            require(info["git_commit"] == sha and info["git_dirty"] is False, f"Wrong provenance: {path}")
            require(info["versions"] == versions, f"Wrong versions: {path}")
            require(info["python"] == platform.python_version(), f"Wrong Python: {path}")
            require(info["method"] == "RK45" and info["run_status"] == "complete", f"Incomplete run: {path}")
            require(load_config(path / "config_resolved.yaml") == config, f"Wrong config: {path}")
        metrics = read_json(base / "metrics.json")
        info = read_json(base / "metadata.json")
        require(metrics["scenarios"] == info["scenarios"], f"Metrics/metadata mismatch: {label}")
        max_error = 0.0
        for name, k in (("A", .01), ("B", .02)):
            result = metrics["scenarios"][name]
            expected_time = (8 if name == "A" else 4) if label == "linear" else 2 * math.log(10)
            require(result["status"] == "event_reached", f"Missing event: {label}/{name}")
            require(result["settings"] == asdict(config.solver), f"Wrong solver settings: {label}/{name}")
            require(result["nfev"] > 0, f"Missing nfev: {label}/{name}")
            error = abs(result["stop_s"] - expected_time)
            require(error <= 1e-6 if label == "linear" else error / expected_time <= 1e-6, f"Event error: {label}/{name}")
            data = np.genfromtxt(base / f"trajectory_{name}.csv", delimiter=",", names=True)
            require(data.dtype.names == ("s", "w_m") and len(data) == 201, f"Wrong trajectory: {label}/{name}")
            require(np.all(np.isfinite(data["s"])) and np.all(np.isfinite(data["w_m"])), "Nonfinite trajectory")
            require(data["s"][0] == 0 and np.all(np.diff(data["s"]) > 0), "Invalid time grid")
            require(data["s"][-1] == result["stop_s"], "CSV/JSON event mismatch")
            require(abs(data["w_m"][-1] - config.solver.w_stop_m) <= 1e-8, "Threshold mismatch")
            exact = .09 - k * data["s"] if label == "linear" else .1 * np.exp(-.5 * data["s"])
            max_error = max(max_error, float(np.max(np.abs(data["w_m"] - exact))))
        require(max_error <= 1e-7, f"Base trajectory error: {label}")
        ratio = metrics["scenarios"]["A"]["stop_s"] / metrics["scenarios"]["B"]["stop_s"]
        require(ratio == metrics["ratio_A_over_B"], "Inconsistent ratio")
        require(abs(ratio - (2 if label == "linear" else 1)) <= 1e-6, "Ratio error")
        with (sweep / "convergence.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        expected = [(field, value, settings, name)
                    for field, value, settings in convergence_settings(config.solver) for name in ("A", "B")]
        require(len(rows) == len(expected) == 26, "Expected 13 settings x 2 scenarios")
        for row, (field, value, settings, name) in zip(rows, expected, strict=True):
            require(row["scenario"] == name and row["varied_parameter"] == field, "Wrong sweep case")
            require(row["value"] == ("" if value is None else str(value)), "Wrong sweep value")
            for key, setting in asdict(settings).items():
                require(float(row[key]) == setting, f"Wrong actual setting: {key}")
            require(row["status"] == "event_reached" and int(row["nfev"]) > 0, "Sweep event/diagnostic missing")
            for key in ("stop_s", "ratio_A_over_B", "ratio_reference", "event_reference_s"):
                require(math.isfinite(float(row[key])) and float(row[key]) > 0, f"Invalid {key}")
            for key, tolerance in (("relative_error", 1e-6), ("event_relative_error", 1e-6), ("trajectory_max_error_m", 1e-7)):
                require(0 <= float(row[key]) <= tolerance, f"Sweep tolerance: {key}")
        sweep_info = read_json(sweep / "metadata.json")
        require(sweep_info["attempts"] == 26 and sweep_info["failures"] == 0, "Incomplete convergence")
        summaries.append(
            f"| {label} | {metrics['scenarios']['A']['stop_s']:.16g} | {metrics['scenarios']['B']['stop_s']:.16g} | "
            f"{ratio:.16g} | {max_error:.6g} | "
            f"{max(float(row['event_relative_error']) for row in rows):.6g} |"
        )
    test_log = (directory / "pytest.log").read_text()
    test_summary = next((line.strip() for line in reversed(test_log.splitlines()) if " passed" in line), None)
    require(test_summary is not None, "Missing successful pytest summary")
    ci = ci_url or "Локальный запуск; ссылка на CI этой ревизии публикуется отдельно в PR."
    report = f"""# Gardenia — приёмочные материалы этапа 1А

| Поле | Значение |
|---|---|
| SHA реализации | `{sha}` |
| Checkout во всех четырёх запусках | `git_dirty: false` |
| Python | {platform.python_version()} |
| Версии | `{json.dumps(versions, ensure_ascii=False)}` |
| Установка | `requirements-lock.txt`, новое окружение Python 3.12 |
| Решатель | RK45; фактические настройки и nfev — в metadata.json и convergence.csv |
| Тесты | {test_summary}; полный журнал: [pytest.log](pytest.log) |
| CI | {ci} |

Я повторил синтетические эксперименты на указанной чистой ревизии и проверил первичные файлы.
Результаты относятся к численному ядру; физическая корректность MRE и эффективность RL здесь не проверяются.

| Пара | s_A | s_B | R | Максимальная ошибка базовой траектории, м | Максимальная относительная ошибка события в серии |
|---|---:|---:|---:|---:|---:|
{chr(10).join(summaries)}

Обе серии содержат по 26 строк (13 конфигураций × 2 сценария); все 52 события достигнуты, отказов нет.
Проверены независимые изменения rtol, atol_m, max_step_norm, output_points и совместное уточнение.
Все первичные результаты находятся в соседних каталогах linear, exponential, convergence_linear и convergence_exponential.

## Команды воспроизведения

После установки из README выполнить из корня чистого checkout; каталоги результатов должны быть новыми:

```bash
mkdir -p results/acceptance_1a
set -o pipefail
python -m pytest -q 2>&1 | tee results/acceptance_1a/pytest.log
python -m gardenia.cli run --config configs/synthetic_pair.yaml --out results/acceptance_1a/linear
python -m gardenia.cli run --config configs/synthetic_exponential.yaml --out results/acceptance_1a/exponential
python -m gardenia.cli convergence --config configs/synthetic_pair.yaml --out results/acceptance_1a/convergence_linear
python -m gardenia.cli convergence --config configs/synthetic_exponential.yaml --out results/acceptance_1a/convergence_exponential
python scripts/acceptance_1a.py --out results/acceptance_1a
```

Материалы подготовлены для ревью; решение о формальном закрытии 1А принимает ревьюер.
"""
    (directory / "acceptance_report.md").write_text(report, encoding="utf-8")
    print(f"Acceptance evidence verified for {sha}: {directory}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--ci-url")
    args = parser.parse_args()
    ci_url = args.ci_url
    if ci_url is None and os.environ.get("GITHUB_RUN_ID"):
        ci_url = f"{os.environ['GITHUB_SERVER_URL']}/{os.environ['GITHUB_REPOSITORY']}/actions/runs/{os.environ['GITHUB_RUN_ID']}"
    verify(args.out, ci_url)

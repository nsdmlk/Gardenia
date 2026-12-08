"""CLI and exported-run acceptance checks T08, T13–T15, plus convergence."""

import csv
from dataclasses import replace
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
from PIL import Image
import pytest
import yaml

from gardenia import cli
from gardenia.config import Scenario, load_config
from gardenia.experiment import convergence_settings, run_convergence, run_experiment
from gardenia.physics.synthetic import ConstantDecay, SYNTHETIC_MODELS

ROOT = Path(__file__).resolve().parents[1]


def strict_json(path):
    def reject_constant(value):
        raise AssertionError(f"Non-standard JSON constant: {value}")
    return json.loads(path.read_text(), parse_constant=reject_constant)


def command(tmp_path, command="run", config=None, out=None):
    return subprocess.run(
        [sys.executable, "-m", "gardenia.cli", command, "--config",
         str(config or ROOT / "configs/synthetic_pair.yaml"), "--out", str(out or tmp_path / "run")],
        cwd=tmp_path, text=True, capture_output=True,
        env={**os.environ, "MPLCONFIGDIR": str(tmp_path / "matplotlib")}, timeout=60,
    )


def test_cli_complete_output_t14(tmp_path):
    config = ROOT / "configs/synthetic_pair.yaml"
    original = config.read_bytes()
    completed = command(tmp_path)
    assert completed.returncode == 0, completed.stderr
    output = tmp_path / "run"
    assert {p.name for p in output.iterdir()} == {
        "config_resolved.yaml", "trajectory_A.csv", "trajectory_B.csv",
        "metrics.json", "metadata.json", "trajectories.png",
    }
    metrics = strict_json(output / "metrics.json")
    info = strict_json(output / "metadata.json")
    assert metrics["kind"] == "synthetic"
    assert metrics["ratio_A_over_B"] == pytest.approx(2, abs=1e-6)
    assert info["method"] == "RK45" and info["run_status"] == "complete"
    assert info["python"].startswith("3.12.")
    assert "git_commit" in info and "git_dirty" in info
    assert load_config(output / "config_resolved.yaml") == load_config(config)
    assert config.read_bytes() == original
    for name, expected in (("A", 8), ("B", 4)):
        data = np.genfromtxt(output / f"trajectory_{name}.csv", delimiter=",", names=True)
        assert data.dtype.names == ("s", "w_m")
        assert len(data) == 201
        assert np.all(np.diff(data["s"]) > 0)
        assert data["s"][-1] == metrics["scenarios"][name]["stop_s"]
        assert data["s"][-1] == pytest.approx(expected, abs=1e-6)
        assert data["w_m"][-1] == pytest.approx(.01, abs=1e-8)
    with Image.open(output / "trajectories.png") as image:
        assert image.width > 100 and image.height > 100
        assert np.asarray(image).std() > 0


def test_repeat_run_preserves_previous_files(tmp_path):
    assert command(tmp_path).returncode == 0
    original = {p.name: p.read_bytes() for p in (tmp_path / "run").iterdir()}
    repeated = command(tmp_path)
    assert repeated.returncode != 0
    assert {p.name: p.read_bytes() for p in (tmp_path / "run").iterdir()} == original


def test_run_metrics_reproducible_t13(tmp_path):
    config = load_config(ROOT / "configs/synthetic_pair.yaml")
    first = run_experiment(config, tmp_path / "first")
    second = run_experiment(config, tmp_path / "second")
    assert first == second


def test_missing_event_exports_null_t08(tmp_path):
    config = load_config(ROOT / "configs/synthetic_pair.yaml")
    config = replace(config, scenarios={"A": config.scenarios["A"], "B": Scenario("constant_state", {})})
    run_experiment(config, tmp_path / "run")
    metrics = strict_json(tmp_path / "run/metrics.json")
    assert metrics["ratio_A_over_B"] is None
    assert metrics["scenarios"]["B"]["stop_s"] is None
    assert metrics["scenarios"]["B"]["status"] == "horizon_reached"
    assert metrics["ratio_unavailable_reason"]


def test_horizon_is_successful_cli_exit(tmp_path):
    raw = yaml.safe_load((ROOT / "configs/synthetic_pair.yaml").read_text())
    raw["solver"]["s_end"] = .01
    path = tmp_path / "short.yaml"
    path.write_text(yaml.safe_dump(raw))
    assert command(tmp_path, config=path).returncode == 0
    metrics = strict_json(tmp_path / "run/metrics.json")
    assert metrics["ratio_A_over_B"] is None


def test_model_failure_cli_exit_and_diagnostics_t10_t15(tmp_path, monkeypatch):
    class BrokenModel(ConstantDecay):
        def __call__(self, s, w):
            raise RuntimeError("deliberate model failure")

    monkeypatch.setitem(SYNTHETIC_MODELS, "constant_decay", BrokenModel)
    exit_code = cli.main(["run", "--config", str(ROOT / "configs/synthetic_pair.yaml"), "--out", str(tmp_path / "run")])
    assert exit_code != 0
    metrics = strict_json(tmp_path / "run/metrics.json")
    assert metrics["ratio_A_over_B"] is None
    for result in metrics["scenarios"].values():
        assert result["status"] == "solver_failed"
        assert "deliberate model failure" in result["message"]
    assert strict_json(tmp_path / "run/metadata.json")["run_status"] == "solver_failed"


def test_invalid_yaml_cli_t15(tmp_path):
    path = tmp_path / "bad.yaml"
    path.write_text("solver: [")
    result = command(tmp_path, config=path)
    assert result.returncode != 0
    assert "Invalid YAML" in result.stderr
    assert not (tmp_path / "run").exists()


def test_convergence_varies_one_setting():
    base = load_config(ROOT / "configs/synthetic_pair.yaml").solver
    for field, _, settings in convergence_settings(base):
        if field not in ("base", "joint_fine"):
            assert replace(settings, **{field: getattr(base, field)}) == base


@pytest.mark.parametrize("filename", ["synthetic_pair.yaml", "synthetic_exponential.yaml"])
def test_convergence_cli_and_analytical_references(tmp_path, filename):
    result = command(tmp_path, "convergence", ROOT / "configs" / filename)
    assert result.returncode == 0, result.stderr
    with (tmp_path / "run/convergence.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 26
    assert {row["varied_parameter"] for row in rows} == {
        "base", "rtol", "atol_m", "max_step_norm", "output_points", "joint_fine",
    }
    for row in rows:
        assert row["status"] == "event_reached"
        assert float(row["event_relative_error"]) <= 1e-6
        assert float(row["trajectory_max_error_m"]) <= 1e-7
    info = strict_json(tmp_path / "run/metadata.json")
    assert info["attempts"] == 26 and info["failures"] == 0


def test_convergence_failure_is_reported(tmp_path, monkeypatch):
    class NonfiniteModel(ConstantDecay):
        def __call__(self, s, w):
            return float("nan")

    monkeypatch.setitem(SYNTHETIC_MODELS, "constant_decay", NonfiniteModel)
    config = load_config(ROOT / "configs/synthetic_pair.yaml")
    assert not run_convergence(config, tmp_path / "failed")
    info = strict_json(tmp_path / "failed/metadata.json")
    assert info["failures"] == info["attempts"] == 26

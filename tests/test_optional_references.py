"""CR01-T01–T04: the complete pipeline must accept an RHS-only model."""

import csv
from dataclasses import replace
import json

import numpy as np
import pytest
import yaml

from gardenia.config import ExperimentConfig, ProgrammaticScenario, load_config
from gardenia.experiment import run_convergence, run_experiment
from gardenia.references import AnalyticalReference
from gardenia.solvers import SolverSettings


class RHSOnly:
    def __init__(self, k):
        self.k = k

    def __call__(self, s, w):
        return -self.k


@pytest.fixture
def config():
    return ExperimentConfig(
        "CR01-RHS-ONLY", SolverSettings(.09, .01, 20),
        {name: ProgrammaticScenario("rhs_only", {"k": k}, RHSOnly)
         for name, k in (("A", .01), ("B", .02))},
    )


def test_rhs_only_full_run_and_exports_cr01_t01_t02(config, tmp_path):
    out = tmp_path / "run"
    metrics = run_experiment(config, out)
    assert metrics == json.loads((out / "metrics.json").read_text())
    assert metrics["ratio_A_over_B"] == pytest.approx(2, abs=1e-6)
    assert metrics["ratio_reference"] is metrics["relative_error"] is None
    assert metrics["ratio_unavailable_reason"] is None
    assert {p.name for p in out.iterdir()} == {
        "config_resolved.yaml", "trajectory_A.csv", "trajectory_B.csv",
        "metrics.json", "metadata.json", "trajectories.png",
    }
    info = json.loads((out / "metadata.json").read_text())
    assert info["run_status"] == "complete"
    for name, expected in (("A", 8), ("B", 4)):
        result = metrics["scenarios"][name]
        assert result["status"] == "event_reached"
        assert result["stop_s"] == pytest.approx(expected, abs=1e-6)
        assert info["scenarios"][name] == result
        data = np.genfromtxt(out / f"trajectory_{name}.csv", delimiter=",", names=True)
        assert len(data) == config.solver.output_points
        assert data["s"][-1] == result["stop_s"]
        assert data["w_m"][-1] == pytest.approx(.01, abs=1e-8)
    resolved = yaml.safe_load((out / "config_resolved.yaml").read_text())
    assert resolved["scenarios"]["A"] == {
        "model": "rhs_only", "params": {"k": .01}, "source": "python_api",
    }
    # A declarative record is not permission to load executable Python via YAML.
    with pytest.raises(ValueError):
        load_config(out / "config_resolved.yaml")


def test_rhs_only_convergence_cr01_t03(config, tmp_path):
    assert run_convergence(config, tmp_path / "sweep")
    with (tmp_path / "sweep/convergence.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 26
    for row in rows:
        assert row["status"] == "event_reached"
        assert float(row["stop_s"]) == pytest.approx(8 if row["scenario"] == "A" else 4, abs=1e-6)
        assert float(row["ratio_A_over_B"]) == pytest.approx(2, abs=1e-6)
        assert int(row["nfev"]) > 0
        for field in ("ratio_reference", "relative_error", "event_reference_s",
                      "event_relative_error", "trajectory_max_error_m"):
            assert row[field] == ""
    info = json.loads((tmp_path / "sweep/metadata.json").read_text())
    assert info["attempts"] == 26 and info["failures"] == 0


@pytest.mark.parametrize("event,trajectory", [(True, False), (False, True), (True, True)])
def test_separate_optional_reference_components(config, tmp_path, event, trajectory):
    scenarios = {}
    for name, scenario in config.scenarios.items():
        k = scenario.params["k"]
        reference = AnalyticalReference(
            event_time=(lambda w0, stop, k=k: (w0 - stop) / k) if event else None,
            trajectory=(lambda s, w0, k=k: w0 - k * s) if trajectory else None,
        )
        scenarios[name] = replace(scenario, reference=reference)
    assert run_convergence(replace(config, scenarios=scenarios), tmp_path / "sweep")
    with (tmp_path / "sweep/convergence.csv").open() as stream:
        for row in csv.DictReader(stream):
            assert bool(row["event_reference_s"]) == event
            assert bool(row["event_relative_error"]) == event
            assert bool(row["ratio_reference"]) == event
            assert bool(row["trajectory_max_error_m"]) == trajectory
            if event:
                assert float(row["relative_error"]) <= 1e-6
            if trajectory:
                assert float(row["trajectory_max_error_m"]) <= 1e-7


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -1, 0, True])
def test_invalid_explicit_event_reference_is_not_missing(config, tmp_path, value):
    scenario = replace(config.scenarios["A"], reference=AnalyticalReference(event_time=lambda a, b: value))
    with pytest.raises(ValueError, match="reference event time"):
        run_experiment(replace(config, scenarios={**config.scenarios, "A": scenario}), tmp_path / "bad")


@pytest.mark.parametrize("trajectory", [lambda s, w: np.zeros(1), lambda s, w: np.full_like(s, np.nan)])
def test_invalid_explicit_trajectory_is_not_missing(config, tmp_path, trajectory):
    scenario = replace(config.scenarios["A"], reference=AnalyticalReference(trajectory=trajectory))
    with pytest.raises(ValueError, match="reference trajectory"):
        run_convergence(replace(config, scenarios={**config.scenarios, "A": scenario}), tmp_path / "bad")


@pytest.mark.parametrize("component", ["event_time", "trajectory"])
def test_explicit_reference_exception_propagates(config, tmp_path, component):
    def broken(*args):
        raise RuntimeError("reference calculation failed")

    scenario = replace(config.scenarios["A"], reference=AnalyticalReference(**{component: broken}))
    with pytest.raises(RuntimeError, match="reference calculation failed"):
        run_convergence(replace(config, scenarios={**config.scenarios, "A": scenario}), tmp_path / "bad")

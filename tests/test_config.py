"""Configuration validation and compatibility with the supplied 1A YAML."""

from pathlib import Path

import pytest
import yaml

from gardenia.config import load_config

ROOT = Path(__file__).resolve().parents[1]


def test_supplied_config_compatibility():
    supplied = ROOT / "docs/TZ_v1.2/Gardenia_C01_v1.2/configs/synthetic_pair.yaml"
    ours = ROOT / "configs/synthetic_pair.yaml"
    assert load_config(supplied) == load_config(ours)
    assert load_config(ours).solver.max_step_norm == .1


@pytest.fixture
def raw():
    return yaml.safe_load((ROOT / "configs/synthetic_pair.yaml").read_text())


@pytest.mark.parametrize("change", [
    lambda c: c.update(kind="mre"),
    lambda c: c.update(experiment_id=""),
    lambda c: c.update(unknown=1),
    lambda c: c.pop("solver"),
    lambda c: c["solver"].update(max_step_norm=.1),
    lambda c: c["solver"].pop("max_step_s"),
    lambda c: c["solver"].update(w0_m="0.09"),
    lambda c: c["solver"].update(output_points=True),
    lambda c: c["scenarios"].pop("B"),
    lambda c: c["scenarios"].update(C=c["scenarios"]["A"]),
    lambda c: c["scenarios"]["A"].update(model="unknown"),
    lambda c: c["scenarios"]["A"].update(model=[]),
    lambda c: c["scenarios"]["A"].update(params={"extra": 1}),
    lambda c: c["scenarios"]["A"].update(params={"k": float("nan")}),
    lambda c: c["scenarios"]["A"].update(params=[]),
])
def test_invalid_config_t09_t15(tmp_path, raw, change):
    change(raw)
    path = tmp_path / "invalid.yaml"
    path.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError):
        load_config(path)


@pytest.mark.parametrize("content", [
    "", "[]", "solver: [", "a: 1\na: 2", "1: value", "!!python/object/apply:os.system ['echo unsafe']",
])
def test_invalid_or_unsafe_yaml(tmp_path, content):
    path = tmp_path / "invalid.yaml"
    path.write_text(content)
    with pytest.raises(ValueError):
        load_config(path)

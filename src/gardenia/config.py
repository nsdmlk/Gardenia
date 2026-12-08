"""Strict YAML configuration for the two-scenario synthetic experiment."""

from dataclasses import asdict, dataclass
from pathlib import Path

import yaml

from gardenia.physics.synthetic import SYNTHETIC_MODELS
from gardenia.solvers import SolverSettings


class UniqueKeyLoader(yaml.SafeLoader):
    """Reject duplicate keys instead of silently replacing experiment settings."""


def unique_mapping(loader, node, deep=False):
    mapping = {}
    for key_node, value_node in node.value:
        key = loader.construct_object(key_node, deep=deep)
        if not isinstance(key, str):
            raise ValueError("Configuration keys must be strings")
        if key in mapping:
            raise ValueError(f"Duplicate configuration key: {key}")
        mapping[key] = loader.construct_object(value_node, deep=deep)
    return mapping


UniqueKeyLoader.add_constructor(yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG, unique_mapping)


def require_fields(value, required, optional, name):
    if not isinstance(value, dict):
        raise ValueError(f"{name} must be a mapping")
    missing = set(required) - value.keys()
    unknown = value.keys() - set(required) - set(optional)
    if missing or unknown:
        raise ValueError(f"{name}: missing fields {sorted(missing)}, unknown fields {sorted(unknown)}")


@dataclass(frozen=True)
class Scenario:
    model: str
    params: dict

    def build(self):
        if not isinstance(self.model, str) or self.model not in SYNTHETIC_MODELS:
            raise ValueError(f"Unknown synthetic model: {self.model!r}")
        if not isinstance(self.params, dict):
            raise ValueError("Model params must be a mapping")
        try:
            return SYNTHETIC_MODELS[self.model](**self.params)
        except TypeError as error:
            raise ValueError(f"Invalid parameters for {self.model}: {error}") from error


@dataclass(frozen=True)
class ExperimentConfig:
    experiment_id: str
    solver: SolverSettings
    scenarios: dict[str, Scenario]
    kind: str = "synthetic"

    def __post_init__(self):
        if not isinstance(self.experiment_id, str) or not self.experiment_id.strip():
            raise ValueError("experiment_id must be a nonempty string")
        if self.kind != "synthetic":
            raise ValueError("kind must be synthetic for Cycle 1A")
        if not isinstance(self.solver, SolverSettings):
            raise ValueError("solver must be SolverSettings")
        require_fields(self.scenarios, ("A", "B"), (), "scenarios")
        for scenario in self.scenarios.values():
            if not isinstance(scenario, Scenario):
                raise ValueError("Each scenario must be a Scenario")
            scenario.build()

    def to_dict(self):
        return asdict(self)


def load_config(path: str | Path) -> ExperimentConfig:
    try:
        raw = yaml.load(Path(path).read_text(encoding="utf-8"), Loader=UniqueKeyLoader)
    except yaml.YAMLError as error:
        raise ValueError(f"Invalid YAML: {error}") from error
    require_fields(raw, ("experiment_id", "kind", "solver", "scenarios"), (), "experiment")
    require_fields(
        raw["solver"], ("w0_m", "w_stop_m", "s_end", "rtol", "atol_m", "output_points"),
        ("max_step_s", "max_step_norm"), "solver",
    )
    settings = dict(raw["solver"])
    step_fields = set(settings) & {"max_step_s", "max_step_norm"}
    if len(step_fields) != 1:
        raise ValueError("Specify exactly one of max_step_s or max_step_norm")
    if "max_step_s" in settings:
        settings["max_step_norm"] = settings.pop("max_step_s")
    require_fields(raw["scenarios"], ("A", "B"), (), "scenarios")
    scenarios = {}
    for name, values in raw["scenarios"].items():
        require_fields(values, ("model", "params"), (), f"scenario {name}")
        scenarios[name] = Scenario(values["model"], values["params"])
    return ExperimentConfig(raw["experiment_id"], SolverSettings(**settings), scenarios, raw["kind"])

"""Declarative configuration for the instantaneous, centred Stage 1B pair."""
from dataclasses import dataclass, asdict

from gardenia.config import require_fields
from gardenia.physics.mre import MREParameters
from gardenia.solvers import SolverSettings


MODEL_VERSION = 'GDN-C01-DEV-001-v1.2-working'
DATA_VERSION = 'Chatziantonaki-2013-arXiv1309.4571v1-table2-TZ1.2'
PROVENANCE = dict(model_version=MODEL_VERSION, data_version=DATA_VERSION, tau_source='none', tau_r_seconds=None)

@dataclass(frozen=True)
class MREConfig:
    experiment_id: str
    physics: MREParameters
    solver: SolverSettings
    kind: str = 'mre'

    def __post_init__(self):
        if not isinstance(self.experiment_id, str) or not self.experiment_id.strip() or self.kind != 'mre':
            raise ValueError('Invalid MRE experiment identifier/kind')
        if not isinstance(self.physics, MREParameters) or not isinstance(self.solver, SolverSettings):
            raise ValueError('Invalid MRE configuration types')
        if not .1134 <= self.solver.w0_m <= .2047:
            raise ValueError('Stage 1B initial width must be in [.1134, .2047] m')

    def to_dict(self):
        return {**asdict(self), **PROVENANCE}


def load_mre_config(raw):
    require_fields(raw, ('experiment_id', 'kind', 'physics', 'solver'), PROVENANCE, 'MRE experiment')
    for key, value in PROVENANCE.items():
        if key in raw and raw[key] != value:
            raise ValueError(f'Unsupported provenance field: {key}')
    require_fields(raw['physics'], MREParameters.__dataclass_fields__, (), 'physics')
    require_fields(raw['solver'], SolverSettings.__dataclass_fields__, (), 'solver')
    return MREConfig(raw['experiment_id'], MREParameters(**raw['physics']), SolverSettings(**raw['solver']), raw['kind'])

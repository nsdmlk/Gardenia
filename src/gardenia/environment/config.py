"""Closed YAML registry; arbitrary factories are available only through Python."""
from dataclasses import dataclass, asdict
from pathlib import Path
import yaml
from gardenia.config import UniqueKeyLoader, require_fields
from gardenia.environment.contracts import TimeScale, LegacyECCDAction, VelocityAction
from gardenia.environment.core import ModelDefinition, EpisodeConfig
from gardenia.physics.composite import legacy_mre, legacy_diagnostics
from gardenia.physics.mre import MREParameters
from gardenia.validation import finite_real


def action_validator(cls):
    def validate(action):
        if not isinstance(action,cls):
            raise ValueError(f'{cls.__name__} required')
    return validate


@dataclass(frozen=True)
class SyntheticDynamics:
    kind: str
    tau_s: float
    rate: float
    def rhs_norm(self,s,w,applied):
        if self.kind=='linear':
            velocity=-self.rate
        elif self.kind=='exponential':
            velocity=-self.rate*w
        elif self.kind=='time_dependent':
            velocity=-(.01+.002*self.tau_s*s)
        else:
            velocity=applied.v_m_per_s
        return self.tau_s*velocity


def legacy_definition(scenario,parameters=MREParameters()):
    model=legacy_mre(scenario,parameters)
    return ModelDefinition(lambda:legacy_mre(scenario,parameters),action_validator(LegacyECCDAction),
        dict(id='mre_v1_2_legacy',version='1.2',source='registry',code_source='gardenia.physics.composite',
             parameters={'scenario':scenario,**model.description()},units={'W':'m','D':'1/m','rhs':'m per s_norm'},
             domain={'W':'positive; numerical event at W_stop','offset_m':[0,.02]}),True,legacy_diagnostics)


def synthetic_definition(kind,tau,rate=.01):
    if kind not in ('linear','exponential','time_dependent','velocity'):
        raise ValueError('Unknown synthetic model')
    rate=finite_real('rate',rate)
    return ModelDefinition(lambda:SyntheticDynamics(kind,tau,rate),action_validator(VelocityAction),
        dict(id=kind,version='1',source='registry',code_source='gardenia.environment.config.SyntheticDynamics',
             parameters={'rate':rate,'tau_s':tau},units={'W':'m','rhs':'m per s_norm'},domain={'W':'real'}))


@dataclass(frozen=True)
class RunConfig:
    experiment_id: str
    definition: ModelDefinition
    episode: EpisodeConfig
    schedule: tuple
    resolved: dict
    def to_dict(self):
        return self.resolved


def load_environment_config(path):
    try:
        raw=yaml.load(Path(path).read_text(),Loader=UniqueKeyLoader)
    except yaml.YAMLError as error:
        raise ValueError(f'Invalid YAML: {error}') from error
    require_fields(raw,('experiment_id','model','time_scale','episode','solver','schedule'),(),'environment')
    if not isinstance(raw['experiment_id'],str) or not raw['experiment_id'].strip():
        raise ValueError('experiment_id required')
    require_fields(raw['time_scale'],('tau_s','kind','source'),(),'time_scale')
    scale=TimeScale(**raw['time_scale'])
    require_fields(raw['episode'],('w0_m','w_stop_m','horizon_s','control_dt_s'),(),'episode')
    require_fields(raw['solver'],('rtol','atol_m','max_step_norm','output_points'),(),'solver')
    episode=EpisodeConfig(scale,**raw['episode'],**raw['solver'])
    model=raw['model']
    require_fields(model,('id',),('scenario','parameters'),'model')
    parameters=model.get('parameters',{})
    if model['id']=='mre_v1_2_legacy':
        require_fields(model,('id','scenario'),('parameters',),'model')
        require_fields(parameters,(),MREParameters.__dataclass_fields__,'parameters')
        p=MREParameters(**parameters)
        definition=legacy_definition(model['scenario'],p)
        resolved_model={'id':model['id'],'scenario':model['scenario'],'parameters':asdict(p)}
        action_type=LegacyECCDAction
        action_fields=('enabled','offset_m')
    else:
        require_fields(model,('id',),('parameters',),'model')
        require_fields(parameters,(),('rate',),'parameters')
        definition=synthetic_definition(model['id'],scale.tau_s,parameters.get('rate',.01))
        resolved_model={'id':model['id'],'parameters':{'rate':parameters.get('rate',.01)}}
        action_type=VelocityAction
        action_fields=('v_m_per_s',)
    if not isinstance(raw['schedule'],list) or not raw['schedule']:
        raise ValueError('Nonempty schedule required')
    schedule=[]
    previous=-1.
    for row in raw['schedule']:
        require_fields(row,('t_s',*action_fields),(),'schedule row')
        t=finite_real('schedule time',row['t_s'])
        if not previous<t<=episode.horizon_s or (not schedule and t!=0):
            raise ValueError('Schedule starts at zero and increases within horizon')
        schedule.append((t,action_type(**{key:row[key] for key in action_fields})))
        previous=t
    resolved={'experiment_id':raw['experiment_id'],'model':resolved_model,'time_scale':asdict(scale),
              'episode':raw['episode'],'solver':raw['solver'],
              'schedule':[{'t_s':t,**asdict(a)} for t,a in schedule]}
    return RunConfig(raw['experiment_id'],definition,episode,tuple(schedule),resolved)

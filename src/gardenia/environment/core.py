"""Episode lifecycle over the existing RK45; no controller or export dependency."""
from dataclasses import dataclass, asdict, replace
from collections.abc import Callable
import json
import numpy as np
from gardenia.solvers import SolverSettings, solve
from gardenia.physics.mre import ThresholdContinuation
from gardenia.validation import positive_real
from gardenia.environment.contracts import State, TimeScale, StepResult, IdealActuator, ExactObserver


@dataclass(frozen=True)
class ModelDefinition:
    factory: Callable
    validate_action: Callable
    description: dict
    continuation: bool = False
    diagnostics: Callable | None = None

    def __post_init__(self):
        if not callable(self.factory) or not callable(self.validate_action):
            raise ValueError('Model factory and action validator required')
        if not isinstance(self.continuation,bool) or (self.diagnostics is not None and not callable(self.diagnostics)):
            raise ValueError('Invalid adapters')
        required={'id','version','source','parameters','code_source','units','domain'}
        if not isinstance(self.description,dict) or not required <= self.description.keys():
            raise ValueError('Incomplete model description')
        for key in ('id','version','source','code_source'):
            if not isinstance(self.description[key],str) or not self.description[key].strip():
                raise ValueError(f'Invalid description: {key}')
        if self.description['source'] not in ('registry','python_api'):
            raise ValueError('Unknown model source')
        if not isinstance(self.description['parameters'],dict) or not self.description['units'] or not self.description['domain']:
            raise ValueError('Explicit parameters, units and domain required')
        json.dumps(self.description,allow_nan=False)
        model=self.factory()
        if not callable(model.rhs_norm):
            raise ValueError('Dynamics.rhs_norm required')


@dataclass(frozen=True)
class EpisodeConfig:
    time_scale: TimeScale
    w0_m: float
    w_stop_m: float
    horizon_s: float
    control_dt_s: float
    rtol: float = 1e-8
    atol_m: float = 1e-10
    max_step_norm: float = 1e-4
    output_points: int = 21

    def __post_init__(self):
        if not isinstance(self.time_scale,TimeScale):
            raise ValueError('Explicit TimeScale required')
        object.__setattr__(self,'horizon_s',positive_real('horizon_s',self.horizon_s))
        object.__setattr__(self,'control_dt_s',positive_real('control_dt_s',self.control_dt_s))
        validated=self.settings(self.w0_m,self.horizon_s)
        for key in ('w0_m','w_stop_m','rtol','atol_m','max_step_norm','output_points'):
            object.__setattr__(self,key,getattr(validated,key))

    def settings(self,w,dt):
        return SolverSettings(w,self.w_stop_m,dt/self.time_scale.tau_s,
                              self.rtol,self.atol_m,self.max_step_norm,self.output_points)


class Environment:
    def __init__(self,definition,config,actuator_factory=IdealActuator,observer_factory=ExactObserver):
        if not isinstance(definition,ModelDefinition) or not isinstance(config,EpisodeConfig):
            raise ValueError('ModelDefinition and EpisodeConfig required')
        self.definition=definition
        self.config=config
        self.description=json.loads(json.dumps(definition.description,allow_nan=False))
        self.actuator_factory=actuator_factory
        self.observer_factory=observer_factory
        self.state=None

    def reset(self):
        self.model=self.definition.factory()
        self.actuator=self.actuator_factory()
        self.observer=self.observer_factory()
        self.state=State(0.,self.config.w0_m)
        self.status='running'
        self.steps=[]
        self.segments=[]
        self.trajectory=[dict(t_s=0.,s_norm=0.,w_m=self.state.w_m,step_id=0)]
        self.observations=[self.observer.observe(self.state)]
        return self.observations[0]

    def step(self,command,dt_s=None):
        if self.state is None or self.status != 'running':
            raise ValueError('reset required before step and after episode completion')
        dt=positive_real('dt_s',self.config.control_dt_s if dt_s is None else dt_s)
        self.definition.validate_action(command)
        applied=self.actuator.apply(command,self.state)
        self.definition.validate_action(applied)
        start=self.state.t_s
        end=min(start+dt,self.config.horizon_s)
        if end <= start:
            raise ValueError('Step is below representable time resolution')
        tau=self.config.time_scale.tau_s
        rhs=lambda s,w: self.model.rhs_norm(start/tau+s,w,applied)
        adapter=ThresholdContinuation(rhs,self.config.w_stop_m) if self.definition.continuation else rhs
        result=solve(adapter,self.config.settings(self.state.w_m,end-start))
        status=result.status
        # Endpoint events have priority over step/horizon boundaries (machine precision only).
        if status=='horizon_reached':
            eps=8*np.finfo(float).eps*max(self.state.w_m,self.config.w_stop_m)
            if abs(float(result.w_m[-1])-self.config.w_stop_m)<=eps:
                try:
                    downward=rhs(float(result.s[-1]),float(result.w_m[-1]))<0
                except Exception as error:
                    result=replace(result,status='solver_failed',message=f'Endpoint RHS: {error}')
                    status='solver_failed'
                else:
                    if downward:
                        result=replace(result,status='event_reached',stop_s=float(result.s[-1]))
                        status='event_reached'
        finish=start+float(result.s[-1])*tau
        if status=='horizon_reached':
            finish=end
            status='horizon_reached' if end==self.config.horizon_s else 'running'
        elif status=='event_reached' and abs(finish-end)<=8*np.finfo(float).eps*max(1.,end):
            finish=end
        self.state=State(finish,float(result.w_m[-1]))
        self.status=status
        observation=self.observer.observe(self.state)
        step=StepResult(observation,len(self.steps)+1,start,finish,dt,command,applied,status,
                        status=='event_reached',status in ('horizon_reached','solver_failed'),
                        finish if status=='event_reached' else None,result.nfev,result.message)
        self.steps.append(step)
        self.segments.append((start,result,applied))
        # A seam belongs to the right command only after this step was actually started.
        self.trajectory[-1]['step_id']=step.step_id
        for s,w in zip(result.s[1:],result.w_m[1:]):
            self.trajectory.append(dict(t_s=start+float(s)*tau,s_norm=start/tau+float(s),
                                        w_m=float(w),step_id=step.step_id))
        self.trajectory[-1]['t_s']=finish
        self.trajectory[-1]['s_norm']=finish/tau
        self.observations.append(observation)
        return step

    def sample(self,times):
        """Engineering-only dense interpolation on the accepted domain."""
        ts=np.asarray(times,dtype=float)
        if self.state is None or not np.all(np.isfinite(ts)) or np.any(ts<0) or np.any(ts>self.state.t_s):
            raise ValueError('Sample outside known trajectory')
        values=[]
        tau=self.config.time_scale.tau_s
        for t in ts.flat:
            if t==0:
                values.append(self.config.w0_m); continue
            for start,r,_ in reversed(self.segments):
                if start<=t and r.dense is not None and t<=start+float(r.s[-1])*tau+1e-13:
                    local=min(float(r.s[-1]),max(0.,(t-start)/tau))
                    values.append(float(r.dense(local)[0])); break
            else:
                raise ValueError('Dense solution unavailable')
        return np.asarray(values).reshape(ts.shape)


def run_schedule(env,schedule):
    """Absolute decision grid plus exact extra boundaries at command changes."""
    if not schedule or schedule[0][0]!=0:
        raise ValueError('Schedule must start at zero')
    previous=-1.
    from gardenia.validation import finite_real
    for t,command in schedule:
        t=finite_real('schedule time',t)
        if not previous<t<=env.config.horizon_s:
            raise ValueError('Schedule times must increase within horizon')
        env.definition.validate_action(command)
        previous=t
    env.reset()
    index=0
    grid_index=1
    while env.status=='running':
        now=env.state.t_s
        while index+1<len(schedule) and schedule[index+1][0]<=now:
            index+=1
        while grid_index*env.config.control_dt_s<=now:
            grid_index+=1
        boundary=min(grid_index*env.config.control_dt_s,env.config.horizon_s,
                     schedule[index+1][0] if index+1<len(schedule) else env.config.horizon_s)
        env.step(schedule[index][1],boundary-now)
    return env

from dataclasses import replace
import json
from pathlib import Path
import numpy as np
import pytest
import yaml
from gardenia import cli
from gardenia.solvers import SolveResult
from gardenia.environment.contracts import TimeScale,VelocityAction,LegacyECCDAction
from gardenia.environment.core import Environment,EpisodeConfig,ModelDefinition,run_schedule
from gardenia.environment.config import synthetic_definition,legacy_definition,load_environment_config
from gardenia.environment.experiment import run_environment

ROOT=Path(__file__).resolve().parents[1]


def env(kind='linear',tau=1.,rate=.01,**kwargs):
    config=EpisodeConfig(TimeScale(tau,'synthetic','analytic test'),**{
        'w0_m':.09,'w_stop_m':.01,'horizon_s':20.,'control_dt_s':.7,'max_step_norm':.05,**kwargs})
    return Environment(synthetic_definition(kind,tau,rate),config)


def test_a2_01_reset():
    e=env()
    with pytest.raises(ValueError): e.step(VelocityAction(0))
    e.reset();e.step(VelocityAction(0));e.reset()
    assert not e.steps and len(e.trajectory)==len(e.observations)==1
    run_schedule(e,[(0,VelocityAction(0))])
    with pytest.raises(ValueError):e.step(VelocityAction(0))
    assert e.reset().w_obs_m==.09


@pytest.mark.parametrize('kind,w0,dt,exact,trajectory',[
    ('linear',.09,.7,8.,lambda t:.09-.01*t),
    ('exponential',.1,.3,2*np.log(10),lambda t:.1*np.exp(-.5*t)),
])
def test_a2_02_03_analytic(kind,w0,dt,exact,trajectory):
    e=env(kind,rate=.5 if kind=='exponential' else .01,w0_m=w0,control_dt_s=dt)
    run_schedule(e,[(0,VelocityAction(0))])
    assert e.status=='event_reached'
    assert e.state.t_s==pytest.approx(exact,abs=max(1e-8,1e-6*exact))
    ts=np.linspace(0,e.state.t_s,301)
    assert np.max(abs(e.sample(ts)-trajectory(ts)))<=1e-8
    assert e.steps[-1].terminated and not e.steps[-1].truncated


@pytest.mark.parametrize('tau',[2.,7.])
def test_a2_04_global_time(tau):
    e=env('time_dependent',tau=tau)
    run_schedule(e,[(0,VelocityAction(0))])
    exact=(-.01+np.sqrt(.0001+.00032))/.002
    assert e.state.t_s==pytest.approx(exact,abs=1e-8)
    ts=np.linspace(0,e.state.t_s,301)
    assert np.max(abs(e.sample(ts)-(.09-.01*ts-.001*ts**2)))<=1e-8


def test_a2_05_off_grid_switch():
    e=env('velocity',tau=2,control_dt_s=.5)
    run_schedule(e,[(0,VelocityAction(-.005)),(1.3,VelocityAction(-.02))])
    assert e.sample([1.3])[0]==pytest.approx(.0835,abs=1e-8)
    assert e.state.t_s==pytest.approx(4.975,abs=1e-8)
    assert 1.5 in [s.t_end_s for s in e.steps] # original regular grid survives extra boundary
    points=[r for r in e.trajectory if r['t_s']==1.3]
    assert len(points)==1
    assert e.steps[points[0]['step_id']-1].applied.v_m_per_s==-.02


@pytest.mark.parametrize('switch,horizon',[(8.,20.),(9.,20.),(8.,8.)])
def test_a2_06_terminal_priority(switch,horizon):
    e=env(control_dt_s=2.,horizon_s=horizon)
    run_schedule(e,[(0,VelocityAction(0)),(switch,VelocityAction(-100))])
    assert e.status=='event_reached' and e.state.t_s==pytest.approx(8.,abs=1e-12)
    assert all(s.applied.v_m_per_s==0 for s in e.steps)


@pytest.mark.parametrize('v',[0.,.01])
def test_a2_07_horizon(v):
    e=env('velocity',horizon_s=2.3)
    run_schedule(e,[(0,VelocityAction(v))])
    assert e.state.t_s==2.3 and e.status=='horizon_reached'
    assert e.steps[-1].truncated and e.steps[-1].event_time_s is None


@pytest.mark.parametrize('mode',['nan','raise','partial'])
def test_a2_08_failure(mode,monkeypatch):
    import gardenia.environment.core as core
    e=env();e.reset();e.step(VelocityAction(0))
    start=e.state
    if mode=='partial':
        def fake(model,settings):
            return SolveResult(np.array([0.,.1]),np.array([settings.w0_m,.08]),'solver_failed',None,5,'partial failure',settings)
        monkeypatch.setattr(core,'solve',fake)
    else:
        class Broken:
            def rhs_norm(self,s,w,u):
                if mode=='raise': raise RuntimeError('bad model')
                return float('nan')
        e.model=Broken()
    r=e.step(VelocityAction(0))
    assert r.status=='solver_failed' and r.event_time_s is None and r.truncated
    assert r.message and e.state.t_s==pytest.approx(start.t_s+(.1 if mode=='partial' else 0))
    assert all(np.isfinite(p['w_m']) for p in e.trajectory)


@pytest.mark.parametrize('dt',[-1,0,True,float('nan'),float('inf')])
def test_a2_09_invalid_step_is_atomic(dt):
    e=env();e.reset();before=(e.state,list(e.steps),list(e.trajectory))
    with pytest.raises(ValueError):e.step(VelocityAction(0),dt)
    assert (e.state,e.steps,e.trajectory)==before
    with pytest.raises(ValueError):e.step(LegacyECCDAction(True,0))
    assert (e.state,e.steps,e.trajectory)==before


@pytest.mark.parametrize('value',[0,-1,True,float('nan')])
def test_a2_09_invalid_scale(value):
    with pytest.raises(ValueError):TimeScale(value,'synthetic','test')


def test_a2_09_yaml_validation(tmp_path):
    raw=yaml.safe_load((ROOT/'configs/c02_2a_legacy.yaml').read_text())
    path=tmp_path/'config.yaml'
    for field,value in [('model',{'id':'os.system'}),('time_scale',{'tau_s':1}),
                        ('schedule',[{'t_s':1,'enabled':True,'offset_m':0}]),
                        ('schedule',[{'t_s':0,'enabled':True,'offset_m':.03}]),
                        ('schedule',[{'t_s':0,'enabled':1,'offset_m':0}]),
                        ('episode',{**raw['episode'],'control_dt_s':True})]:
        path.write_text(yaml.safe_dump({**raw,field:value}))
        with pytest.raises(ValueError):load_environment_config(path)
    path.write_text(yaml.safe_dump(raw)+'\nexperiment_id: duplicate\n')
    with pytest.raises(ValueError):load_environment_config(path)
    path.write_text(yaml.safe_dump({**raw,'extra':1}))
    with pytest.raises(ValueError):load_environment_config(path)


def test_a2_15_independent_environments():
    a,b=env(),env();a.reset();b.reset()
    for _ in range(3):
        for e in (a,b):
            r=e.step(VelocityAction(0))
            assert r.applied==r.command and r.observation.w_obs_m==e.state.w_m
            assert not hasattr(r,'state') and not hasattr(r,'trajectory')
    assert a.state==b.state and a.steps==b.steps
    a.reset();assert len(b.steps)==3


def test_a2_16_export_determinism_cli(tmp_path):
    config=load_environment_config(ROOT/'configs/c02_2a_synthetic.yaml')
    for name in ('one','two'):
        assert run_environment(config,tmp_path/name)
    for filename in ('trajectory.csv','steps.csv','observations.csv','metrics.json'):
        assert (tmp_path/'one'/filename).read_bytes()==(tmp_path/'two'/filename).read_bytes()
    resolved=tmp_path/'one/config_resolved.yaml'
    assert load_environment_config(resolved).to_dict()==config.to_dict()
    for path in tmp_path.rglob('*.json'):
        json.loads(path.read_text(),parse_constant=lambda v:pytest.fail(v))
    with pytest.raises(FileExistsError):run_environment(config,tmp_path/'one')
    assert cli.main(['env-run','--config',str(ROOT/'configs/c02_2a_legacy.yaml'),'--out',str(tmp_path/'legacy')])==0
    assert (tmp_path/'legacy/physics.csv').exists()
    points=np.genfromtxt(tmp_path/'legacy/trajectory.csv',delimiter=',',names=True)
    assert np.all(np.diff(points['t_s'])>0)
    assert np.allclose(points['t_s']/1021.7582426484305,points['s_norm'])


def test_a2_10_python_api_without_optional_methods(tmp_path):
    class Custom:
        def rhs_norm(self,s,w,u):return -.01
    old=env()
    d=replace(old.definition,factory=Custom,description={**old.definition.description,
        'source':'python_api','id':'custom','code_source':'test_environment.Custom'})
    e=Environment(d,old.config);run_schedule(e,[(0,VelocityAction(0))])
    assert e.state.t_s==pytest.approx(8.) and d.diagnostics is None


def test_a2_08_failed_export_and_a2_16_optional_diagnostics(tmp_path):
    from gardenia.environment.config import RunConfig
    class Broken:
        def rhs_norm(self,s,w,u):raise RuntimeError('deliberate failure')
    base=env()
    definition=replace(base.definition,factory=Broken,description={**base.definition.description,
        'source':'python_api','id':'broken','code_source':'test_environment.Broken'})
    config=RunConfig('failure',definition,base.config,((0.,VelocityAction(0)),),
                     {'source':'python_api','model':definition.description,'episode':asdict_for_test(base.config)})
    assert not run_environment(config,tmp_path/'failure')
    result=json.loads((tmp_path/'failure/metrics.json').read_text())
    assert result['status']=='solver_failed' and result['event_time_s'] is None
    assert result['final_known_state']=={'t_s':0.,'w_m':.09}
    assert not (tmp_path/'failure/physics.csv').exists()
    assert json.loads((tmp_path/'failure/metadata.json').read_text())['run_status']=='solver_failed'


def asdict_for_test(value):
    from dataclasses import asdict
    return asdict(value)

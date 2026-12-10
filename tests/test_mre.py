"""Stage 1B acceptance M01–M07; reference files are test evidence only."""
import csv
from dataclasses import replace
import json
import math
from pathlib import Path

import numpy as np
import pytest
import yaml

from gardenia.config import load_config
from gardenia import cli
from gardenia.physics.mre import MREParameters, MagneticIsland, ThresholdContinuation, profile, efficiency, quadrature_time
from gardenia.mre_experiment import evaluate, save_pair, study, table_data, convergence_cases
from gardenia.solvers import SolverSettings, solve

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT/'docs/TZ_v1.2/Gardenia_C01_v1.2'


@pytest.fixture
def config():
    return load_config(ROOT/'configs/mre_pair.yaml')


def test_geometry_m01():
    p = MREParameters()
    assert p.rs == pytest.approx(1.9/math.sqrt(6), rel=1e-8)
    assert p.btheta == pytest.approx(.45956466159851417, rel=1e-8)
    assert p.epsilon == pytest.approx(p.rs/6.2)
    assert replace(p, epsilon_mode='global').epsilon == pytest.approx(1.9/6.2)
    assert replace(p, lengths_mode='q_gradient').lq == pytest.approx(1.5*p.rs)
    assert MagneticIsland(p,'A').diagnostics(.1247)['I_cd_A'] == pytest.approx(math.pi**1.5*p.rs*.01904*110200)


def test_profiles_m02():
    assert profile(.1247,'A') == profile(.2,'A') == (110200.,.01904)
    j, d = profile(.1247,'B')
    assert j == pytest.approx(220306.74, rel=1e-8)
    assert d == pytest.approx(.01988513, rel=1e-8)
    assert profile(.2,'B') != profile(.1247,'B')


def test_efficiency_m03():
    assert efficiency(1) == pytest.approx(.151, rel=1e-8)
    assert efficiency(2) == pytest.approx(.28+.06*math.exp(-.5), rel=1e-8)
    assert efficiency(2-1e-10) == pytest.approx(.316, abs=1e-9)
    for name in ('A','B'):
        model = MagneticIsland(MREParameters(),name)
        assert model.breakpoint/profile(model.breakpoint,name)[1] == pytest.approx(2)


def test_switch_offset_and_current_m04():
    p = MREParameters()
    a = MagneticIsland(p,'A')
    b = MagneticIsland(p,'B')
    assert replace(a,on=False)(0,.1247) == replace(b,on=False)(0,.1247)
    assert replace(a,on=False).diagnostics(.1247)['D_cd_per_m'] == 0
    d = profile(.1247,'A')[1]
    zero = a.diagnostics(.1247)
    assert zero['overlap'] == 1
    shifted = replace(a,offset_m=d).diagnostics(.1247)
    assert shifted['D_cd_per_m']/zero['D_cd_per_m'] == pytest.approx(math.exp(-1))
    doubled = MagneticIsland(replace(p,current_factor=2),'A').diagnostics(.1247)
    assert doubled['D_cd_per_m'] == pytest.approx(2*zero['D_cd_per_m'])


@pytest.mark.parametrize('name,expected',[('A',.011188556669107836),('B',.006979545641728605)])
def test_control_quadrature_m05(config,name,expected):
    model = MagneticIsland(config.physics,name)
    quad = quadrature_time(model,config.solver)
    assert quad == pytest.approx(expected, rel=1e-8)
    result = solve(ThresholdContinuation(model,.001),config.solver)
    assert result.status == 'event_reached'
    assert result.stop_s == pytest.approx(quad,rel=1e-5)


def test_threshold_and_failure_m07(config):
    model = MagneticIsland(config.physics,'A')
    with pytest.raises(ValueError):
        model(0,0)
    adapter = ThresholdContinuation(model,.001)
    assert adapter(0,-.1) == model(0,.001)
    assert adapter.calls_below_threshold == 1
    with pytest.raises(ValueError):
        adapter(0,float('nan'))
    with pytest.raises(ValueError):
        replace(config.solver,w0_m=.001)
    results, _, metrics = evaluate(replace(config,solver=replace(config.solver,s_end=1e-7)))
    assert all(r.status == 'horizon_reached' for r in results.values())
    assert metrics['ratio_A_over_B'] is None
    assert all(r['stop_s'] is None and r['t_event_seconds'] is None for r in metrics['scenarios'].values())
    broken = ThresholdContinuation(lambda s,w: float('nan'),.001)
    assert solve(broken,config.solver).status == 'solver_failed'


def test_quadrature_rejects_nonmonotone_branch(config):
    with pytest.raises(ValueError, match='F.W.'):
        quadrature_time(MagneticIsland(config.physics,'A',on=False),config.solver)


@pytest.mark.parametrize('field,value', [('epsilon_mode','bad'),('lengths_mode','bad'),('B0_T',0),('beta_p',float('nan')),('current_factor',3),('m',True),('q_s',2)])
def test_invalid_physics(field,value):
    with pytest.raises(ValueError):
        replace(MREParameters(),**{field:value})


def test_config_strict_and_roundtrip(config,tmp_path):
    path = tmp_path/'resolved.yaml'
    path.write_text(yaml.safe_dump(config.to_dict()))
    assert load_config(path) == config
    raw = config.to_dict(); raw['physics']['unapproved_coefficient'] = 2
    path.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError):
        load_config(path)


def test_pair_export_and_cli(config,tmp_path):
    out = tmp_path/'run'
    assert cli.main(['run','--config',str(ROOT/'configs/mre_pair.yaml'),'--out',str(out)]) == 0
    metrics = json.loads((out/'metrics.json').read_text())
    for name in ('A','B'):
        data = np.genfromtxt(out/f'trajectory_{name}.csv',delimiter=',',names=True)
        assert len(data) == 201 and np.all(data['w_m']>0)
        assert data['s'][-1] == metrics['scenarios'][name]['stop_s']
        assert data['w_m'][-1] == pytest.approx(.001,abs=config.solver.atol_m)
        assert np.allclose(data['dw_ds'],config.physics.rs**2*(data['D_class_per_m']+data['D_bs_per_m']+data['D_cd_per_m']))
        assert metrics['scenarios'][name]['tau_source']=='none'
        assert metrics['scenarios'][name]['quadrature_relative_error'] <= 1e-5
    with pytest.raises(FileExistsError):
        save_pair(config,out)


def test_series_m06_and_convergence(config,tmp_path):
    out = tmp_path/'study'
    assert study(config,out)
    rows = list(csv.DictReader((out/'table2_comparison.csv').open()))
    control = list(csv.DictReader((REFERENCE/'reference_results/table2_comparison.csv').open()))
    # Source-column names are read explicitly below; these are independent results.
    control = [r for r in control if float(r['offset_m'])==float(r['delay_seconds'])==0]
    assert len(rows)==len(control)==10
    for row, ref in zip(rows,control):
        assert float(row['w0_m'])==float(ref['w0_m'])
        assert float(row['ratio_model'])==pytest.approx(float(ref['ratio_model']),rel=2e-5)
        for n in ('A','B'):
            assert float(row[f'quadrature_relative_error_{n}'])<=1e-5
            assert float(row[f's_{n}'])==pytest.approx(float(ref[f'{n}_stop_s']),rel=1e-5)
    alt = list(csv.DictReader((out/'alternatives.csv').open()))
    alt_ref = list(csv.DictReader((REFERENCE/'reference_results/alternatives.csv').open()))
    assert len(alt)==len(alt_ref)==40
    for row,ref in zip(alt,alt_ref):
        assert float(row['ratio_model'])==pytest.approx(float(ref['ratio_model']),rel=2e-5)
    conv = list(csv.DictReader((out/'convergence.csv').open()))
    assert len(conv)==34
    assert all(r['status']=='event_reached' for r in conv)
    summary=json.loads((out/'summary.json').read_text())
    assert summary['primary']['within_5']==summary['primary']['completed']==10
    assert summary['primary']['rms_pct']==pytest.approx(.9252,abs=.001)
    assert summary['threshold_ratio_change']<=.005
    for field,_,settings in convergence_cases(config.solver):
        if field not in ('base','joint_fine'):
            assert replace(settings,**{field:getattr(config.solver,field)})==config.solver
    data,digest=table_data()
    import hashlib
    assert digest==hashlib.sha256((REFERENCE/'data/table2.csv').read_bytes()).hexdigest()

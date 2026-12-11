"""Stage 1C acceptance M08–M12 and independent reference CSV comparison."""
import csv
from dataclasses import replace
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from gardenia import cli
from gardenia.config import load_config
from gardenia.mre_experiment import table_data
from gardenia.mre_extended import (aggregate_groups, calibration, evaluate_case, pair_row,
                                   study, time_metrics, convergence_cases)
from gardenia.solvers import SolverSettings
from gardenia.switching import solve_switched

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT/'docs/TZ_v1.2/Gardenia_C01_v1.2'


@pytest.fixture
def config():
    return load_config(ROOT/'configs/mre_pair.yaml')


def read_csv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def test_switch_continuity_and_global_time_m08():
    settings = SolverSettings(2, .1, 2, max_step_norm=.01)
    result = solve_switched(lambda s,w: -.25, lambda s,w: -s, settings, 1.)
    r = result.trajectory
    assert result.w_at_on_m == pytest.approx(1.75)
    assert len(result.segments) == 2
    assert result.segments[1].w_m[0] == result.segments[0].w_m[-1]
    assert np.all(np.diff(r.s) > 0) and np.count_nonzero(r.s == 1) == 1
    assert r.s[-1] == 2
    assert r.w_m[-1] == pytest.approx(.25, abs=1e-10)  # uses global, not local time


@pytest.mark.parametrize('s_on', [1., 1.5])
def test_event_before_or_at_switch_m09(s_on):
    calls = []
    result = solve_switched(lambda s,w: -1., lambda s,w: calls.append(s) or -1.,
                            SolverSettings(2.,1.,2.,max_step_norm=.05),s_on)
    assert result.status == 'event_before_on' and len(result.segments)==1 and not calls
    assert result.trajectory.stop_s == pytest.approx(1.)
    m = time_metrics(result,10.,'test_calibration')
    assert m['t_event_seconds'] == pytest.approx(10.) and m['t_post_seconds'] is None


@pytest.mark.parametrize('s_on', [-1.,2.,float('nan'),True])
def test_invalid_switch(s_on):
    with pytest.raises(ValueError):
        solve_switched(lambda s,w: 0.,lambda s,w: 0.,SolverSettings(2.,1.,2.),s_on)


def test_zero_switch_and_no_fabricated_event_m09_m10():
    off_calls = []
    settings = SolverSettings(2.,1.,2.)
    immediate = solve_switched(lambda s,w: off_calls.append(s) or 0.,lambda s,w: -1.,settings,0.)
    assert not off_calls and len(immediate.segments)==1
    assert time_metrics(immediate)['t_event_seconds'] is None
    assert time_metrics(immediate)['tau_source']=='none'
    assert time_metrics(immediate,10.,'test')['t_post_seconds']==pytest.approx(10.)
    for off, on in ((lambda s,w: 0.,lambda s,w: 0.),
                    (lambda s,w: float('nan'),lambda s,w: -1.),
                    (lambda s,w: 0.,lambda s,w: float('nan'))):
        result = solve_switched(off,on,settings,1.)
        assert result.status in ('horizon_reached','solver_failed')
        assert result.trajectory.stop_s is None
        assert time_metrics(result,10.,'test')['t_post_seconds'] is None
        assert np.all(np.diff(result.trajectory.s) > 0)
    with pytest.raises(ValueError):
        time_metrics(immediate,10.)
    with pytest.raises(ValueError):
        time_metrics(immediate,None,'test')


def test_fixed_calibration_m10(config):
    scale = calibration(config)
    assert scale['tau_r_seconds']==pytest.approx(1021.7582426484306,rel=1e-10)
    assert scale['implied_eta_ohm_m']==pytest.approx(6.067803638201322e-10,rel=1e-10)
    assert scale == calibration(replace(config,solver=replace(config.solver,w0_m=.2047,rtol=1e-10)))
    for altered in (replace(config,physics=replace(config.physics,current_factor=2)),
                    replace(config,solver=replace(config.solver,w_stop_m=.002))):
        with pytest.raises(ValueError,match='approved'):
            calibration(altered)
    record = next(r for r in table_data(full=True)[0] if r['delay_seconds']==2)
    results,_,metrics = evaluate_case(config,record,scale)
    a,b = results['A'],results['B']
    np.testing.assert_array_equal(a.segments[0].s,b.segments[0].s)
    np.testing.assert_array_equal(a.segments[0].w_m,b.segments[0].w_m)
    assert a.w_at_on_m == b.w_at_on_m
    for m in metrics['scenarios'].values():
        assert m['t_event_seconds']==m['stop_s']*scale['tau_r_seconds']
        assert m['t_post_seconds']==pytest.approx(m['t_event_seconds']-2,abs=1e-14)
        assert m['tau_source']==scale['tau_source']


def test_failed_and_horizon_cases_remain_in_groups_m11(config,monkeypatch):
    import gardenia.mre_extended as module
    records,_ = table_data(full=True)
    scale = calibration(config)
    # Inject a solver failure, while keeping valid physical models/export diagnostics.
    original_solve = module.solve_switched
    def broken_solve(off,on,settings,s_on):
        return original_solve(lambda s,w: float('nan'),lambda s,w: float('nan'),settings,s_on)
    monkeypatch.setattr(module,'solve_switched',broken_solve)
    rows = [pair_row(r,evaluate_case(config,r,scale)[2]) for r in records]
    assert len(rows)==60 and all(r['ratio_model'] is None for r in rows)
    groups = aggregate_groups(rows)
    assert len(groups)==6
    assert all(g['attempted']==g['expected']==20 and g['completed']==0 and g['n_post']==0
               and g['rms_post_pct'] is None for g in groups)
    monkeypatch.setattr(module,'solve_switched',original_solve)
    short = replace(config,solver=replace(config.solver,s_end=.002))
    record = records[0]
    m = evaluate_case(short,record,scale)[2]
    assert all(x['status']=='horizon_reached' for x in m['scenarios'].values())
    assert m['ratio_model'] is None


def test_partial_failure_export_retains_all_attempts(config,tmp_path,monkeypatch):
    import gardenia.mre_extended as module
    original = module.solve_switched
    def fail_one_width(off,on,settings,s_on):
        if settings.w0_m == .1134:
            on = lambda s,w: float('nan')
        return original(off,on,settings,s_on)
    monkeypatch.setattr(module,'solve_switched',fail_one_width)
    out = tmp_path/'partial'
    assert not study(config,out)
    summary=json.loads((out/'summary.json').read_text())
    assert summary['individual_attempts']==120 and summary['completed']==108
    rows=read_csv(out/'table2_comparison.csv')
    assert len(rows)==60
    failed=[r for r in rows if float(r['w0_m'])==.1134]
    assert len(failed)==6
    assert all(r[f'{n}_status']=='solver_failed' and r[f'{n}_stop_s']==''
               and r[f'{n}_t_post_seconds']=='' for r in failed for n in ('A','B'))
    assert all(g['n_post']==g['completed']==18 and g['attempted']==20 for g in summary['groups'])
    assert json.loads((out/'metadata.json').read_text())['run_status']=='incomplete'


def test_all_60_pairs_reference_export_convergence_m11_m12(config,tmp_path):
    out = tmp_path/'extended'
    source = ROOT/'src/gardenia/data/table2.csv'
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    assert cli.main(['mre-extended','--config',str(ROOT/'configs/mre_pair.yaml'),'--out',str(out)])==0
    rows = read_csv(out/'table2_comparison.csv')
    refs = read_csv(REFERENCE/'reference_results/table2_comparison.csv')
    key = lambda r: tuple(float(r[k]) for k in ('w0_m','offset_m','delay_seconds'))
    refs = {key(r):r for r in refs}
    assert len(rows)==len({key(r) for r in rows})==len(refs)==60
    assert sum(float(r['offset_m'])==float(r['delay_seconds'])==0 for r in rows)==10
    assert sum(r[f'{n}_calibration_point']=='True' for r in rows for n in ('A','B'))==1
    for row in rows:
        ref = refs[key(row)]
        for name in ('A','B'):
            assert row[f'{name}_status']=='event_reached'
            assert row[f't{name}_pub_seconds']==ref[f't{name}_pub_seconds']
            assert float(row[f'{name}_stop_s'])==pytest.approx(float(ref[f'{name}_stop_s']),rel=1e-5)
            assert float(row[f'{name}_w_at_on_m'])==pytest.approx(float(ref[f'{name}_w_at_on_m']),rel=1e-5)
            for metric in ('post','event'):
                assert float(row[f'{name}_t_{metric}_seconds'])==pytest.approx(float(ref[f'{name}_t_{metric}_seconds']),rel=2e-5)
    summary = json.loads((out/'summary.json').read_text())
    assert summary['completed']==summary['individual_attempts']==120
    assert summary['numerical_acceptance'] and summary['convergence_acceptance']
    groups = summary['groups']
    assert [g['rms_post_pct'] for g in groups]==pytest.approx([2.57923,15.14484,2.52632,12.887,2.979,8.691],abs=.01)
    assert [g['rms_event_pct'] for g in groups]==pytest.approx([2.57923,1.83414,2.52632,2.36,2.979,3.50],abs=.01)
    assert groups[0]['n_post_excluding_calibration']==19
    assert groups[0]['rms_post_pct_excluding_calibration']==pytest.approx(2.646235,abs=.001)
    assert all(g['completed']==g['expected']==g['n_post']==20 for g in groups)
    assert len(read_csv(out/'convergence.csv'))==60
    checks=json.loads((out/'convergence_checks.json').read_text())['checks']
    assert len(checks)==12 and all(c['passed'] for c in checks)
    for variant,settings in convergence_cases(config.solver):
        if variant.startswith('max_step'):
            assert replace(settings,max_step_norm=config.solver.max_step_norm)==config.solver
    for path in out.rglob('*.json'):
        json.loads(path.read_text(),parse_constant=lambda value: pytest.fail(f'Nonfinite JSON: {path}: {value}'))
    for path in (out/'pairs').glob('*/metrics.json'):
        m = json.loads(path.read_text())
        for name,result in m['scenarios'].items():
            assert result['settings']['w0_m']==m['case']['w0_m']
            assert result['segments'] and all('settings' in seg for seg in result['segments'])
            trajectory=np.genfromtxt(path.parent/f'trajectory_{name}.csv',delimiter=',',names=True)
            assert np.all(np.diff(trajectory['s'])>0)
            assert trajectory['s'][-1]==result['stop_s']
            assert trajectory['w_m'][-1]==pytest.approx(.001,abs=1e-10)
            assert np.count_nonzero(trajectory['s']==result['s_on'])==1
    assert (out/'control_trajectories.png').stat().st_size>10000
    assert (out/'group_errors.png').stat().st_size>10000
    assert (out/'free_rhs.csv').exists() and (out/'free_trajectory.csv').exists()
    assert hashlib.sha256(source.read_bytes()).hexdigest()==digest
    assert digest==hashlib.sha256((REFERENCE/'data/table2.csv').read_bytes()).hexdigest()
    with pytest.raises(FileExistsError):
        study(config,out)


def test_cli_rejects_synthetic_and_invalid_horizon(config,tmp_path):
    assert cli.main(['mre-extended','--config',str(ROOT/'configs/synthetic_pair.yaml'),
                     '--out',str(tmp_path/'bad')])==1
    with pytest.raises(ValueError,match='horizon'):
        study(replace(config,solver=replace(config.solver,s_end=.001)),tmp_path/'short')
    assert not (tmp_path/'short').exists()

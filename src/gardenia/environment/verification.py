"""Acceptance experiments; reference CSVs are evidence, never model inputs."""
import csv
import hashlib
import json
from dataclasses import replace, asdict
import numpy as np
from gardenia.config import load_config
from gardenia.environment.contracts import TimeScale,LegacyECCDAction
from gardenia.environment.core import EpisodeConfig,Environment,run_schedule
from gardenia.environment.config import legacy_definition
from gardenia.mre_experiment import table_data,write_csv
from gardenia.mre_extended import calibration,aggregate_groups
from gardenia.experiment import write_json
from gardenia.physics.mre import MagneticIsland, ThresholdContinuation
from gardenia.switching import solve_switched

BASELINE_SHA='e6ca61805fa89b98ec0bdf68644374bc42e8c9f2'


def verify_baseline(root):
    manifest=json.loads((root/'tests/data/c02_2a_baseline.json').read_text())
    if manifest['source_sha']!=BASELINE_SHA:
        raise ValueError('Unexpected baseline SHA')
    for path,digest in manifest['files'].items():
        if hashlib.sha256((root/path).read_bytes()).hexdigest()!=digest:
            raise ValueError(f'Baseline changed: {path}')
    return manifest


def make_environment(config,scale,name,w0,dt=.5,fine=False,horizon=None):
    s=config.solver
    episode=EpisodeConfig(TimeScale(scale['tau_r_seconds'],'calibrated',scale['tau_source']),
        w0,s.w_stop_m,s.s_end*scale['tau_r_seconds'] if horizon is None else horizon,dt,
        1e-12 if fine else s.rtol,1e-14 if fine else s.atol_m,1e-5 if fine else s.max_step_norm,21)
    return Environment(legacy_definition(name,config.physics),episode)


def scenario(env,offset,delay,free=False):
    schedule=[(0.,LegacyECCDAction(delay==0 and not free,offset))]
    if delay>0 and not free:schedule.append((delay,LegacyECCDAction(True,offset)))
    return run_schedule(env,schedule)


def reference_series(root,out):
    manifest=verify_baseline(root)
    config=load_config(root/'configs/mre_pair.yaml');scale=calibration(config)
    path=root/'docs/TZ_v1.2/Gardenia_C01_v1.2/reference_results/table2_comparison.csv'
    with path.open() as f:refs={tuple(float(r[k]) for k in ('w0_m','offset_m','delay_seconds')):r for r in csv.DictReader(f)}
    rows=[]
    for record in table_data(full=True)[0]:
        row=dict(record);ref=refs[tuple(record[k] for k in ('w0_m','offset_m','delay_seconds'))]
        posts=[]
        for name in ('A','B'):
            e=scenario(make_environment(config,scale,name,record['w0_m']),record['offset_m'],record['delay_seconds'])
            event=e.steps[-1].event_time_s
            post=event-record['delay_seconds'] if event is not None and event>record['delay_seconds'] else None
            on=e.sample([record['delay_seconds']])[0] if e.state.t_s>=record['delay_seconds'] else None
            values={'status':e.status,'stop_s':event/scale['tau_r_seconds'] if event else None,
                    'w_at_on_m':float(on) if on is not None else None,'t_event_seconds':event,'t_post_seconds':post,
                    'error_event_pct':100*(event/record[f't{name}_pub_seconds']-1) if event else None,
                    'error_post_pct':100*(post/record[f't{name}_pub_seconds']-1) if post else None,
                    'calibration_point':name=='A' and (record['w0_m'],record['offset_m'],record['delay_seconds'])==(.1247,0,0)}
            passed=e.status==ref[f'{name}_status']=='event_reached'
            for key in ('stop_s','t_event_seconds','t_post_seconds'):
                expected=float(ref[f'{name}_{key}'])
                error=abs(values[key]/expected-1) if values[key] is not None else None
                values[key+'_relative_error']=error
                passed &= error is not None and error<=1e-5
            expected=float(ref[f'{name}_w_at_on_m'])
            passed &= on is not None and abs(on-expected)<=1e-7+1e-6*abs(expected)
            values['passed']=bool(passed)
            row.update({f'{name}_{k}':v for k,v in values.items()})
            posts.append(post)
        ratio=posts[0]/posts[1] if all(p is not None and p>0 for p in posts) else None
        row['ratio_model']=ratio;row['ratio_pub']=record['tA_pub_seconds']/record['tB_pub_seconds']
        row['ratio_relative_error']=abs(ratio/float(ref['ratio_model'])-1) if ratio else None
        row['ratio_error_pct']=100*(ratio/row['ratio_pub']-1) if ratio else None
        row['passed']=row['A_passed'] and row['B_passed'] and row['ratio_relative_error'] is not None and row['ratio_relative_error']<=1e-5
        rows.append(row)
    groups=aggregate_groups(rows)
    primary=[r for r in rows if r['offset_m']==r['delay_seconds']==0]
    summary={'baseline':manifest,'calibration':scale,'solver':asdict(config.solver),'physics':asdict(config.physics),'control_dt_s':.5,'pairs':len(rows),'attempts':len(rows)*2,
             'completed':sum(r[f'{n}_status']=='event_reached' for r in rows for n in ('A','B')),
             'passed':all(r['passed'] for r in rows),'groups':groups,
             'primary_rms_ratio_pct':float(np.sqrt(np.mean([r['ratio_error_pct']**2 for r in primary]))) if all(r['ratio_model'] for r in primary) else None,
             'max_time_relative_error':max(r[f'{n}_{k}_relative_error'] or 0 for r in rows for n in ('A','B') for k in ('stop_s','t_event_seconds','t_post_seconds'))}
    out.mkdir(parents=True,exist_ok=False)
    write_csv(out/'table2_comparison.csv',rows);write_csv(out/'groups.csv',groups)
    write_json(out/'summary.json',summary)
    return summary


def partition_series(root,out):
    config=load_config(root/'configs/mre_pair.yaml');scale=calibration(config)
    rows=[]
    for name in ('A','B'):
        for label,delay,free in (('active',0.,False),('delayed',2.,False),('free',0.,True)):
            horizon=.02*scale['tau_r_seconds'] if free else config.solver.s_end*scale['tau_r_seconds']
            for fine in (False,True):
                template=make_environment(config,scale,name,.1247,horizon,fine,horizon)
                tau=scale['tau_r_seconds']
                old_off=ThresholdContinuation(MagneticIsland(config.physics,name,on=False),.001)
                old_on=ThresholdContinuation(MagneticIsland(config.physics,name,on=not free),.001)
                reference=solve_switched(old_off,old_on,template.config.settings(.1247,horizon),delay/tau)
                reference_end=float(reference.trajectory.s[-1])*tau
                def reference_sample(times):
                    result=[]
                    for time in times:
                        active=delay>0 and time>=delay and len(reference.segments)>1
                        segment=reference.segments[-1] if active else reference.segments[0]
                        local=(time-(delay if active else 0.))/tau
                        result.append(float(segment.dense(min(float(segment.s[-1]),max(0.,local)))[0]))
                    return np.asarray(result)
                for dt in (.25,.5,1.,horizon):
                    actual=scenario(make_environment(config,scale,name,.1247,dt,fine,horizon),0.,delay,free)
                    # Dense output, not interpolation of sparse exported CSV samples.
                    times=np.linspace(0,min(reference_end,actual.state.t_s),1001)
                    expected=reference_sample(times);values=actual.sample(times)
                    width_scaled=float(np.max(abs(values-expected)/(1e-7+1e-6*abs(expected))))
                    event=actual.steps[-1].event_time_s;ref_event=reference.trajectory.stop_s*tau if reference.trajectory.stop_s is not None else None
                    event_error=abs(event/ref_event-1) if event is not None and ref_event is not None else None
                    passed=actual.status==reference.status and width_scaled<=1 and (free or event_error is not None and event_error<=1e-5)
                    rows.append(dict(scenario=name,branch=label,horizon_s=horizon,control_dt_s=dt,fine=fine,status=actual.status,
                                     rtol=actual.config.rtol,atol_m=actual.config.atol_m,max_step_norm=actual.config.max_step_norm,
                                     event_time_s=event,event_relative_error=event_error,max_width_error_over_tolerance=width_scaled,passed=bool(passed)))
    out.mkdir(parents=True,exist_ok=False);write_csv(out/'partition.csv',rows)
    summary={'attempts':len(rows),'passed':all(r['passed'] for r in rows if r['fine']),
             'base_passed':all(r['passed'] for r in rows if not r['fine']),
             'base_time_passed':all((r['branch']=='free' and r['status']=='horizon_reached') or (r['event_relative_error'] is not None and r['event_relative_error']<=1e-5 and r['status']=='event_reached') for r in rows),
             'base_width_failures':sum(not r['passed'] for r in rows if not r['fine']),
             'fine_max_width_error_over_tolerance':max(r['max_width_error_over_tolerance'] for r in rows if r['fine']),
             'max_width_error_over_tolerance':max(r['max_width_error_over_tolerance'] for r in rows),
             'max_time_relative_error':max(r['event_relative_error'] or 0 for r in rows)}
    write_json(out/'summary.json',summary)
    return summary

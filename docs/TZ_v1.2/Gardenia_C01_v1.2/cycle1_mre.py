"""Gardenia Cycle 1 reference audit, NOT the team's production solver.

This executable specifies one explicit working convention; it does not recover the
original authors' code. Only positive W is physical; RK trial continuation below
W_stop is numerical only. Reference quadrature splits the efficiency breakpoint.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
from dataclasses import dataclass, replace, asdict
from pathlib import Path
import platform
import sys

import numpy as np
import scipy
from scipy.integrate import solve_ivp, quad
import yaml

ROOT = Path(__file__).resolve().parent
MU0 = 4 * math.pi * 1e-7


@dataclass(frozen=True)
class Physics:
    R0_m: float = 6.2
    a_m: float = 1.9
    B0_T: float = 5.51
    q_s: float = 1.5
    m: int = 3
    beta_p: float = 0.5
    epsilon_mode: str = 'local'
    lengths_mode: str = 'unit_m'
    current_factor: float = 1.0
    offset_model: str = 'gaussian_at_rs'

    def __post_init__(self):
        if (self.q_s != 1.5 or self.m != 3 or not all(math.isfinite(x) and x > 0 for x in
                (self.R0_m, self.a_m, self.B0_T, self.beta_p, self.current_factor))):
            raise ValueError('Invalid parameters or unsupported mode; Cycle 1 is 3/2 only')
        if self.epsilon_mode not in ('local', 'global') or self.lengths_mode not in ('unit_m', 'q_gradient'):
            raise ValueError('Unknown epsilon or lengths convention')
        if self.offset_model != 'gaussian_at_rs':
            raise ValueError('Unknown offset convention')

    @property
    def rs(self): return self.a_m / math.sqrt(6)

    @property
    def Btheta(self): return self.rs * self.B0_T / (self.q_s * self.R0_m)

    @property
    def epsilon(self): return (self.rs if self.epsilon_mode == 'local' else self.a_m) / self.R0_m

    @property
    def Lq(self): return 1.0 if self.lengths_mode == 'unit_m' else 1.5 * self.rs

    @property
    def Lp(self): return self.Lq


@dataclass(frozen=True)
class Settings:
    rtol: float = 1e-8
    atol_m: float = 1e-10
    max_step_norm: float = 1e-4
    w_stop_m: float = 0.001
    s_end: float = 0.2

    def __post_init__(self):
        if not all(math.isfinite(x) and x > 0 for x in asdict(self).values()):
            raise ValueError('Solver settings must be finite and positive')


def profile(w, scenario):
    if scenario == 'A': return 0.1102e6, 0.01904
    if scenario == 'B': return (0.8942 * w + 0.1088) * 1e6, 0.0079 * w + 0.0189
    raise ValueError('Expected A or B')


def efficiency(x):
    if not math.isfinite(x) or x <= 0: raise ValueError('Expected x > 0')
    g = 0.3*x if x < 2 else math.exp(-1/x)
    return 0.07*x*x + (0.34 - 0.07*x*x)*g


def terms(w, p, scenario, offset=0.0, on=True):
    if not math.isfinite(w) or w <= 0: raise ValueError('Physical domain W > 0')
    if not math.isfinite(offset) or offset < 0: raise ValueError('offset must be nonnegative')
    rs = p.rs
    classic = -p.m / rs - w / (2.44 * p.a_m**2)
    bootstrap = math.sqrt(p.epsilon)*p.beta_p*(p.Lq/p.Lp)/w*(
        w*w/(w*w+(0.01*rs)**2) + w*w/(w*w+28*(0.02*rs)**2) - (0.015*rs/w)**2)
    cd = 0.0
    if on:
        j, d = profile(w, scenario)
        current = p.current_factor*math.pi**1.5*rs*d*j
        mis = math.exp(-(offset/d)**2)
        cd = -(16/math.pi)*MU0*p.Lq*current*efficiency(w/d)*mis/(rs*p.Btheta*w*w)
    return classic, bootstrap, cd


def rhs(w, p, scenario, offset=0.0, on=True):
    return p.rs**2 * sum(terms(w,p,scenario,offset,on))


def breakpoint(scenario):
    # W=2*d(W)
    return 2*0.01904 if scenario == 'A' else 2*0.0189/(1-2*0.0079)


def quadrature(w0, p, scenario, settings, offset=0.0):
    """Independent integration in W for monotone, immediate-on branch only."""
    lo = settings.w_stop_m
    if w0 <= lo: raise ValueError('W0 must exceed W_stop')
    # Reject if a sampled equilibrium/growth invalidates the monotone assumption.
    # This is a numerical guard, not a proof for arbitrary inputs.
    if any(rhs(w,p,scenario,offset) >= 0 for w in np.geomspace(lo,w0,1025)):
        raise ValueError('Quadrature not applicable: non-decreasing RHS sampled')
    bp = breakpoint(scenario)
    pts = [lo] + ([bp] if lo < bp < w0 else []) + [w0]
    return sum(quad(lambda w: -1/rhs(w,p,scenario,offset), a,b,
                    epsabs=1e-13, epsrel=1e-11,limit=200)[0]
               for a,b in zip(pts[:-1],pts[1:]))


def solve(w0, p, scenario, settings, offset=0.0, s_on=0.0):
    """Separate free/on segments exactly at s_on. No result past terminal event."""
    stop, end = settings.w_stop_m, settings.s_end
    if not all(math.isfinite(v) for v in (w0,offset,s_on)) or not (w0 > stop and offset >= 0 and 0 <= s_on < end):
        raise ValueError('Invalid initial state, offset or switching time')
    if scenario not in ('A','B'): raise ValueError('Invalid scenario')
    nfev, trial_extensions = 0, 0
    at_on = w0 if s_on == 0 else None
    def segment(start, finish, initial, on):
        nonlocal nfev, trial_extensions
        def f(s,y):
            nonlocal trial_extensions
            w = float(y[0])
            if not math.isfinite(w): raise ValueError('Nonfinite trial state')
            # Explicit constant continuation of RHS below stop, only used in RK
            # internal evaluations/dense root bracketing; not a physical clamp.
            if w < stop:
                trial_extensions += 1
                return [rhs(stop,p,scenario,offset,on)]
            return [rhs(w,p,scenario,offset,on)]
        def event(s,y): return y[0]-stop
        event.terminal=True
        event.direction=-1
        sol=solve_ivp(f,(start,finish),[initial],method='RK45',events=event,
                      rtol=settings.rtol,atol=settings.atol_m,max_step=settings.max_step_norm)
        nfev += sol.nfev
        return sol
    def output(status, s_event=None, message=''):
        return dict(status=status, stop_s=s_event, w_at_on_m=at_on,
                    nfev=nfev, trial_extensions=trial_extensions,message=message)
    try:
        if s_on > 0:
            pre=segment(0,s_on,w0,False)
            if not pre.success: return output('solver_failed',message=pre.message)
            if len(pre.t_events[0]):
                return output('event_before_on',float(pre.t_events[0][0]))
            at_on=float(pre.y[0,-1])
        post=segment(s_on,end,at_on,True)
        if not post.success: return output('solver_failed',message=post.message)
        if len(post.t_events[0]): return output('event_reached',float(post.t_events[0][0]))
        return output('horizon_reached')
    except (ValueError, FloatingPointError, OverflowError) as e:
        return output('solver_failed',message=str(e))


def read_table(path=ROOT/'data/table2.csv'):
    with open(path, newline='', encoding='utf-8') as f:
        rows=[{k:float(v) for k,v in x.items()} for x in csv.DictReader(f)]
    keys={(r['w0_m'],r['offset_m'],r['delay_seconds']) for r in rows}
    if len(rows)!=60 or len(keys)!=60: raise ValueError('Table 2 must contain 60 unique pairs')
    return rows


def load_config(path=ROOT/'configs/mre_pair.yaml'):
    cfg=yaml.safe_load(Path(path).read_text(encoding='utf-8'))
    return cfg, Physics(**cfg['physics']),Settings(**cfg['solver'])


def pct(model, ref): return 100*(model/ref-1) if model is not None else None


def rms(values):
    vals=[v for v in values if v is not None]
    return math.sqrt(sum(v*v for v in vals)/len(vals)) if vals else None


def write_csv(path, rows):
    with open(path,'w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def audit(config=ROOT/'configs/mre_pair.yaml', table=ROOT/'data/table2.csv', out=ROOT/'reference_results'):
    cfg,p,s=load_config(config)
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    rows=read_table(table)
    w=cfg['control']['w0_m']
    if cfg['control']['offset_m']!=0 or cfg['control']['delay_seconds']!=0 or cfg['calibration']['method']!='single_control_A':
        raise ValueError('Reference audit supports only specified zero offset / immediate calibration')
    control=[r for r in rows if r['w0_m']==w and r['offset_m']==0 and r['delay_seconds']==0][0]
    assert control['tA_pub_seconds']==cfg['calibration']['published_A_seconds']
    qa,qb=[quadrature(w,p,k,s) for k in ('A','B')]
    tau=control['tA_pub_seconds']/qa
    conv=[]
    def conv_row(label,value,settings):
        for k in ('A','B'):
            q=quadrature(w,p,k,settings)
            r=solve(w,p,k,settings)
            conv.append(dict(series=label,value=value,scenario=k,**asdict(settings),quadrature_s=q,
                status=r['status'],rk45_s=r['stop_s'],relative_error=abs(r['stop_s']/q-1) if r['status']=='event_reached' else None,
                trial_extensions=r['trial_extensions']))
    conv_row('base',0,s)
    for key,vals in [('rtol',[1e-5,1e-7,1e-9,1e-11]),('atol_m',[1e-5,1e-7,1e-9,1e-11]),('max_step_norm',[1e-3,1e-4,1e-5]),('w_stop_m',[.002,.001,.0005,.0001])]:
        for v in vals: conv_row(key,v,replace(s,**{key:v}))
    conv_row('joint_fine',0,replace(s,rtol=1e-10,atol_m=1e-12,max_step_norm=1e-5))
    write_csv(out/'convergence.csv',conv)
    results=[]
    for row in rows:
        r=dict(row);delay=row['delay_seconds'];offset=row['offset_m'];w0=row['w0_m']
        for k in ('A','B'):
            x=solve(w0,p,k,s,offset,delay/tau)
            r.update({f'{k}_{name}':value for name,value in x.items()})
            event=x['stop_s']*tau if x['stop_s'] is not None else None
            post=event-delay if x['status']=='event_reached' else None
            r[f'{k}_t_event_seconds']=event
            r[f'{k}_t_post_seconds']=post
            ref=row[f't{k}_pub_seconds']
            r[f'{k}_error_post_pct']=pct(post,ref)
            r[f'{k}_error_event_pct']=pct(event,ref) if x['status']=='event_reached' else None
            r[f'{k}_calibration_point']=(k=='A' and row==control)
        ra=r['A_t_post_seconds'];rb=r['B_t_post_seconds']
        r['ratio_pub']=row['tA_pub_seconds']/row['tB_pub_seconds']
        r['ratio_model']=ra/rb if ra is not None and rb is not None and rb>0 else None
        r['ratio_error_pct']=pct(r['ratio_model'],r['ratio_pub'])
        results.append(r)
    write_csv(out/'table2_comparison.csv',results)
    primary=[r for r in results if r['offset_m']==r['delay_seconds']==0]
    alternatives=[]
    for eps,lengths,factor in [('local','unit_m',1.),('local','q_gradient',1.),('global','q_gradient',1.),('local','unit_m',2.)]:
        pp=replace(p,epsilon_mode=eps,lengths_mode=lengths,current_factor=factor)
        for r in primary:
            a,b=[quadrature(r['w0_m'],pp,k,s) for k in ('A','B')]
            alternatives.append(dict(epsilon_mode=eps,lengths_mode=lengths,current_factor=factor,w0_m=r['w0_m'],ratio_model=a/b,ratio_pub=r['ratio_pub'],error_pct=pct(a/b,r['ratio_pub'])))
    write_csv(out/'alternatives.csv',alternatives)
    groups=[]
    for off in (0,.01,.02):
        for d in (0.,2.):
            g=[r for r in results if r['offset_m']==off and r['delay_seconds']==d]
            post=[r[f'{k}_error_post_pct'] for r in g for k in ('A','B')]
            total=[r[f'{k}_error_event_pct'] for r in g for k in ('A','B')]
            held=[r[f'{k}_error_post_pct'] for r in g for k in ('A','B') if not r[f'{k}_calibration_point']]
            groups.append(dict(offset_m=off,delay_seconds=d,expected=20,completed=sum(x is not None for x in post),rms_post_pct=rms(post),rms_event_pct=rms(total),noncalibration_completed=sum(x is not None for x in held),rms_post_excluding_calibration_pct=rms(held)))
    write_csv(out/'groups.csv',groups)
    summary=dict(config=cfg,environment=dict(python=sys.version.split()[0],platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__),rs_m=p.rs,Btheta_T=p.Btheta,epsilon=p.epsilon,Lq_m=p.Lq,Lp_m=p.Lp,control=dict(sA=qa,sB=qb,ratio_model=qa/qb,ratio_published=control['tA_pub_seconds']/control['tB_pub_seconds'],error_pct=pct(qa/qb,control['tA_pub_seconds']/control['tB_pub_seconds'])),tau_calibrated_seconds=tau,eta_p_implied_ohm_m=.82*MU0*p.rs**2/tau,primary=dict(expected=10,completed=sum(r['ratio_error_pct'] is not None for r in primary),within_5=sum(r['ratio_error_pct'] is not None and abs(r['ratio_error_pct'])<=5 for r in primary),rms_pct=rms([r['ratio_error_pct'] for r in primary]),max_abs_pct=max(abs(r['ratio_error_pct']) for r in primary if r['ratio_error_pct'] is not None)),groups=groups,convergence_max_relative_error=max(r['relative_error'] for r in conv if r['relative_error'] is not None),convergence_failures=sum(r['relative_error'] is None for r in conv))
    (out/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(json.dumps({k:summary[k] for k in ('control','tau_calibrated_seconds','primary','convergence_max_relative_error','convergence_failures','groups')},indent=2))
    if summary['primary']['completed']!=10 or summary['convergence_failures'] or any(g['completed']!=20 for g in groups):
        raise RuntimeError('One or more reference cases did not complete; see exported diagnostics')
    return summary


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',type=Path,default=ROOT/'configs/mre_pair.yaml')
    parser.add_argument('--table',type=Path,default=ROOT/'data/table2.csv')
    parser.add_argument('--out',type=Path,required=True,help='New (not existing) output directory')
    args=parser.parse_args();audit(args.config,args.table,args.out)

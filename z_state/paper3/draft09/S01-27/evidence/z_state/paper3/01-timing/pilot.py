"""Synthetic pairwise power for a specified cooling timing error. No raw signals."""
from pathlib import Path
import sys, csv
import numpy as np
from scipy.special import ndtr, ndtri
ROOT = Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parents[1] / 'textor' / 'TEXTOR-008'))
from data008 import Trace, FILES, T_ON, T_OFF
from model import advance, observe

def calculate():
    threshold = ndtri(.80) - ndtri(.05)
    sigma = .2  # percentage points
    for src in FILES:
        tr = Trace(src)
        for n,dt in [(24,.025),(48,.0125),(96,.00625)]:
            hot=advance(tr,"on",.30,q=2.8,n=n,dt=dt,end=21)
            for beam in [.01904,.005]:
                cold=advance(tr,"off",[.30,.36,.39],beam=beam,n=n,dt=dt,end=11)
                for case,delta,idx in [('aligned20',0.,1),('aligned30',0.,2),
                                       ('cooling_only',.2,2),('shared_clock',.2,2)]:
                    # Each pair shares the same pre-off profile, so any independent
                    # snapshot at the true instant just before switch-off cancels.
                    on_shift = delta if case=='shared_clock' else 0.
                    m0=np.r_[100*observe(hot,T_ON,on_shift)[0],8*observe(cold,T_OFF,delta)[0]]
                    m1=np.r_[100*observe(hot,T_ON)[0],8*observe(cold,T_OFF)[idx]]
                    diff=m0-m1
                    g=float(np.linalg.norm(diff))
                    p=float(ndtr(ndtri(.05)+g/sigma))
                    st=delta/np.sqrt(threshold**2-(g/sigma)**2) if delta>0 and g/sigma<threshold else ''
                    if n==96 and beam==.01904:
                        print(src,case,round(g,6),round(p,6),st)
                    yield dict(source=src,case=case,modes=n,step_ms=dt,beam_mm=1000*beam,
                        D0=.30,D1=[.30,.36,.39][idx],delta0_on_ms=on_shift,delta0_off_ms=delta,
                        delta1_both_ms=0.,gap_on_pp=np.linalg.norm(diff[:11]),gap_off_pp=np.linalg.norm(diff[11:]),
                        gap_total_pp=g,power_at_05=p,clock_sigma_limit_ms=st,
                        **{f'mean{j}_{i:02}':v for j,m in enumerate([m0,m1]) for i,v in enumerate(m)})
if __name__=="__main__":
    rows=list(calculate())
    assert len(rows)==48
    with (ROOT / 'results.csv').open('w',newline='',encoding='utf-8') as f:
        out=csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)

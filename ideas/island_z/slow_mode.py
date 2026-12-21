"""Stress test: a spatially uniform, separately relaxing perturbation.

This branch is deliberately excluded from the no-mean bound. It tests how
much that physical assumption matters, without fitting relaxation times.
"""
from math import pi
import numpy as np
from scipy.integrate import solve_ivp
from probe import (CHANNELS, MODES, STOP, baseline, coupling, model, moments,
                   speed, witness, write)


def slow_run(ch, tau0, sign, *, fine=False):
    w0, chi = .145, .1
    a,k,z = moments(MODES)
    # Maximize the uniform component subject to the same matched starts.
    b = sign*witness(np.eye(MODES+1)[0],[np.r_[1.,a],np.r_[1.,k]])
    assert abs(b).sum()<.5
    assert max(abs(np.r_[1.,v]@b) for v in (a,k)) < 1.e-14
    m=model(ch)
    n2=np.arange(1.,len(b))**2

    # Independent variable: decreasing width. Integrate the two time
    # differences directly rather than subtracting large final times.
    def rhs(w, y):
        t,s,_ = y
        q = b[0]*np.exp(-t/tau0)+(k*b[1:])@np.exp(-n2*s)
        v = speed(m,w)
        f = coupling(w)*q
        assert v-f > 0
        return np.array([1.,4*pi*pi*chi/w**2, f/v])/(f-v)
    y = np.zeros(3)
    for start,stop in ((w0,m.breakpoint),(m.breakpoint,STOP)):
        sol=solve_ivp(rhs,(start,stop),y,method='DOP853',first_step=1e-8,
                      max_step=.00025 if fine else .001,
                      rtol=2e-12 if fine else 2e-10,atol=[1e-14,1e-12,1e-16])
        assert sol.success
        y=sol.y[:,-1]
    assert abs(y[0]-baseline(ch,w0)-y[2])<2e-8
    return y[2],b[0]


if __name__=='__main__':
    rows=[]
    for tau0 in (.001,.01,.1,1.,5.):
        for ch in CHANNELS:
            bplus,b0=slow_run(ch,tau0,1)
            bminus,_=slow_run(ch,tau0,-1)
            fine,_=slow_run(ch,tau0,1,fine=True)
            assert abs(fine-bplus)<1e-9
            rows.append(dict(tau0_s=tau0,channel=ch,amplitude=b0,
                             plus_ms=bplus*1e3,minus_ms=bminus*1e3,
                             gap_ms=(bplus-bminus)*1e3,refinement_ns=abs(fine-bplus)*1e9))
        print('tau0 (s), pair range (ms)',tau0,np.percentile([r['gap_ms'] for r in rows[-6:]],[0,100]))
    write('slow.csv',rows)

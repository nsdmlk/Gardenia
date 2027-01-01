"""Try to break the cumulative envelopes with discrete linear programmes.
Use the analytic heat-series coefficients of a dense grid of initial bends.
Each new position x is allowed to choose its own extremal mixture.
"""
import numpy as np
from scipy.optimize import linprog
from bounds import controls, write, W0
n=2*np.arange(40)+1
k=n*np.pi/2
u=(1.-np.linspace(0,1,1001))
# finite truncated heat series, normalized AFTER cooling
s=1-u
z,(_,_,z0,_,_,sB,tB,_)=controls(len(n))
s=np.r_[s,z0,sB,tB]
P=(2*((-1.)**np.arange(len(n)))/k*np.exp(-.01*n**2))*np.sinc(np.outer(1-s,k)/np.pi)
c=P.sum(axis=1)
P/=c[:,None]
mu=P@(((-1.)**np.arange(len(n)))/k)
rows=[]
for bounded in [False,True]:
    idx=s<.999 if bounded else s<=1.
    mat=P[idx]
    eq=np.vstack((np.ones(idx.sum()),mu[idx]))
    cap=(.05/((1-s[idx])*c[idx]))[None,:] if bounded else None
    for x in np.linspace(.01,.99,99):
        h=np.sin(k*x)/k
        for sign,j in [(1,11 if bounded else 3),(-1,4)]:
            obj=sign*(mat@h)
            ans=linprog(obj,A_ub=cap,b_ub=[1.8*W0/2] if bounded else None,
                        A_eq=eq,b_eq=[1.,2/np.pi],method="highs",
                        options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
            assert ans.success
            delta=ans.fun-sign*(z[j]@h)
            rows.append(dict(slope_limit=bounded,x=x,kind='min' if sign==1 else 'max',
                             absolute_residual=abs(delta)))
print(len(rows),'LP checks. Maximum absolute residual:',max(r['absolute_residual'] for r in rows))
assert max(r["absolute_residual"] for r in rows)<1e-7
write("lp.csv",rows)

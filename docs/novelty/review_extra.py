"""Alternative input readings and exact forward nonlinear controls."""
from review_milp import V,solve,root,csv,np
from scipy.optimize import brentq
old=V.copy()
with (root/'audit_minima.csv').open('w',newline='') as fp:
    out=csv.writer(fp)
    out.writerow('reading clock max_ms sum_ms count count_at_51_75'.split())
    for name in ['as_printed','A_minus10','B_plus10']:
        V[:]=old
        if name=='A_minus10':V[14,2]-=10
        if name=='B_plus10':V[14,3]+=10
        for c in [None,0,2000]:
            vals=[solve(c,mode) for mode in ['max','sum','count']]
            out.writerow([name,'free' if c is None else c,*np.round(vals,5),solve(c,'count',51.75) if c is None else ''])
V[:]=old
# Exact scalar dynamics -W' = g*k + h*W. Separate intervals in h*W/k.
rng=np.random.default_rng(140025)
def diff(g,h,k,left,right):
    return np.log1p(h*(right-left)/(g*k+h*left))/h
def contrast(g):
    return np.array([diff(g,.01,.01,.11,.13),diff(g,.04,.008,.17,.19)])
def recover(obs):
    def eq(g):
        v=contrast(g)
        return v[0]*obs[1]-v[1]*obs[0]
    return brentq(eq,.05,10)
err=[]
for _ in range(2000):
    g,b=rng.uniform(.25,3),rng.uniform(.7,1.3)
    a=rng.uniform(-1,1,2)
    left=np.log1p(np.array([.11,.85])/g)/np.array([.01,.04])
    obs=(a+b*(left+contrast(g)))-(a+b*left)
    fit=recover(obs)
    err.append([abs(g-fit),abs(b-obs[0]/contrast(fit)[0])])
print('max nonlinear errors',np.max(err,axis=0))
assert np.max(err)<1e-9

"""Heuristic discovery of a dual support. See standalone.py for the exact check."""
from independent import *
import numpy as np
from scipy.optimize import linprog
def build(m):
    n,hard,ring,free=masks(m)
    W=data(out/f'weights{m}.json')
    bits=W['bits'];E=edges(bits,n,ring)
    t=float(next(a for a in sp.nroots(P[m]) if a.is_real and 1<a<2))
    w=[np.polyval([float(Q(z)) for z in v],t) for v in W["descending"]]
    ans={}
    for b in range(1,n,2):
        c=(b+1)%n;s=w[:];s[b]=s[c]=0
        target=t*(w[b]+w[c])
        def dfs(seq,length):
            i=seq[-1]
            if i==b:
                if abs(length-target)<1e-6:
                    a,v=coeff([b]+seq,n,E,hard)
                    ans[tuple(a),tuple(v)]=seq
                return
            for j in range(n):
                if (i,j) in E and j not in seq:
                    d=length+(0 if (i,j) in hard else s[i]+s[j])
                    if d<=target+1e-6:dfs(seq+[j],d)
        dfs([c],0.)
    A=np.array([np.array(a)-t*np.array(v) for a,v in ans])
    F,sign=field(m)
    for seed in range(20):
        lp=linprog(np.random.default_rng(seed).random(len(A)),A_eq=np.vstack((A.T,np.ones(len(A)))),b_eq=[0]*n+[1])
        if not lp.success:continue
        support=[k for k,y in zip(ans,lp.x) if y>1e-8]
        M=algebra(support,F)
        ker=kernel([list(v) for v in zip(*M)],F)
        for vec in ker:
            if not vec[0]:continue
            u=[v/vec[0] for v in vec]
            if all(sign(i)>0 for i in u):
                spec={'polynomial':[int(i) for i in sp.Poly(P[m],X).all_coeffs()],'millionths':digits[m],
                      'bits':bits,'weights':W['descending'],'dual_paths':[ans[k] for k in support],
                      'dual_weights':[[str(z) for z in v.to_list()] for v in u]}
                (out/f'cert{m}.json').write_text(json.dumps(spec,indent=1))
                print('dual OK',m,len(ans),len(u),flush=True);return
    raise ValueError(m)
for m in range(4,12):build(m)


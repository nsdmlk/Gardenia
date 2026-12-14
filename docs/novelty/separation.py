"""Delay-only change of CD gain versus clock nuisance parameters."""
import csv
import numpy as np
from scipy.optimize import minimize_scalar
from eccd_inverse import grid,labels,root,X,Y

def run(n):
    w,d,r=grid(n)
    def T(g):
        den=d*g+r
        assert den.min()>0
        return (w/den).sum(1)
    x,y=T(1).reshape(2,-1)
    L=X+y-x+2000
    z=Y-L
    s=-(w*d/(d+r)**2).sum(1)[60:]
    def f(g):return T(g)[60:]-y
    W,D,B=np.array([(float(u),float(v),int(k=='B')) for u,v,k in labels]).T
    allrows=np.ones(60,bool)
    ones=np.ones((60,1))
    channel=np.eye(6)[np.arange(60)%6]
    folds={'width':[W==u for u in np.unique(W)],'offset':[D==v for v in np.unique(D)]}
    def rms(v):return np.sqrt(np.mean(v*v))
    results=[]
    print(np.round(z.reshape(10,6),1))
    from eccd_inverse import U
    assert (np.diff(U[1].reshape(10,6),axis=0)>0).all()
    for g0 in [.95,1.05]:
        assert (np.diff(f(g0).reshape(10,6),axis=0)*(1-g0)>0).all()
    zz=z.reshape(10,6)
    print("contrasts",zz[8,1]-zz[0,1],zz[9,2]-zz[2,2])
    rng=np.random.default_rng(20261214)
    simulations=[]
    for name,A in [('fixed',ones[:,:0]),('shift',ones),('AB',np.c_[ones,B]),('channel',channel),('affine',np.c_[ones,L])]:
        P=np.eye(60)-A@np.linalg.pinv(A)
        q=P@s
        assert np.linalg.norm(q@A)<1e-4
        if name in ("shift","affine"):
            noise=rng.standard_normal((20000,60))
            for g0 in [1.,.99,1.01]:
                signal=350+f(g0)
                if name=="affine":signal=signal+.01*(L+f(g0))
                for sigma in [30,100,200]:
                    stat=(signal@q/sigma+noise@q)/np.linalg.norm(q)
                    simulations.append([name,g0,sigma,len(stat),int((abs(stat)>1.959963985).sum())])
        def fit(train,free):
            def calc(g):
                F=f(g)
                design=np.c_[ones,L+F] if name=='affine' else A
                b=np.linalg.lstsq(design[train],(z-F)[train],rcond=None)[0]
                return F+design@b-z,b
            if free:
                opt=minimize_scalar(lambda g:rms(calc(g)[0][train])**2,bounds=(.8,1.2),method='bounded',options={'xatol':1e-12})
                assert opt.success
                g=opt.x
            else:g=1.
            err,b=calc(g)
            return g,err,b
        g,e,b=fit(allrows,True)
        print(name,'sens,linear,g,rms0,1,pars',np.round([rms(q)*.01,q@z/(q@q),g,rms(fit(allrows,False)[1]),rms(e)],6),b.round(6))
        for split,tests in folds.items():
            if name=="channel" and split=="offset":continue
            for free in [False,True]:
                errors=[];gs=[]
                for test in tests:
                    gain,err,coef=fit(~test,free)
                    errors.extend(err[test]);gs.append(gain)
                    for i in np.flatnonzero(test):
                        results.append([name,split,int(free),*labels[i],gain,err[i]])
                assert len(errors)==60
                print(split,free,round(float(rms(np.array(errors))),2),np.round([min(gs),max(gs)],6))
    return results,simulations
if __name__=='__main__':
    check,_=run(24)
    rows,sim=run(48)
    assert max(abs(a[-1]-b[-1]) for a,b in zip(check,rows))<.01
    with (root/'separation_noise.csv').open('w',newline='') as fp:
        out=csv.writer(fp)
        out.writerow('clock gain sigma_ms n rejected'.split())
        out.writerows(sim)
    with (root/'separation.csv').open('w',newline='') as fp:
        out=csv.writer(fp)
        out.writerow('clock split allow_gain W0_m offset_m scenario gain error_ms'.split())
        out.writerows(rows)


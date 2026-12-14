"""Blocked cross-validation of the delay increment. No changes to Gardenia."""
import csv
import numpy as np
from eccd_inverse import X,Y,labels,grid,root
from scipy.stats import spearmanr
from scipy.optimize import minimize_scalar, brentq

w,d,r=grid(48)
def time(g,start=60):
    sl=slice(start,start+60)
    den=d[sl]*np.asarray(g)[...,None]+r[sl]
    assert den.min()>0
    return (w[sl]/den).sum(1)

x,y=time(1,0),time(1)
W,D,B=np.array([(float(u),float(v),int(k=='B')) for u,v,k in labels]).T
p=np.log(W/.16)
q=(D/.02)**2
one=np.ones(60)
features={'W':[one,B,p],'D':[one,B,q],'WD':[one,B,p,q],
          'separate':[one,B,p,q,B*p,B*q],'interaction':[one,B,p,q,B*p,B*q,p*q,B*p*q]}
folds={'width':[W==u for u in np.unique(W)],'offset':[D==v for v in np.unique(D)],
       'high':[W>=.1853],'low':[W<=.14]}
def rms(z):return np.sqrt(np.mean(z**2))
with (root/'eccd_inverse.csv').open() as f:
    rows=list(csv.DictReader(f))
with (root/'eccd_cv.csv').open('w',newline='') as f:
    out=csv.writer(f)
    out.writerow('clock_ms split model W0_m offset_m scenario gain_actual gain_prediction observed_increment_ms predicted_increment_ms error_ms'.split())
    for c in [0,2000]:
        block=[a for a in rows if a['mode']=='increment' and float(a['clock_ms'])==c]
        assert [(a['W0_m'],a['offset_m'],a['scenario']) for a in block]==labels
        g=np.array([float(a['ratio']) for a in block])
        assert np.allclose(time(g)-x+c,Y-X,rtol=0,atol=1e-6)
        delta=Y-X-(y-x+c)
        print(c,'rho',np.round([spearmanr(W[j::6],g[j::6]).statistic for j in range(6)],3))
        print('D2>D0',np.sum(g.reshape(10,6)[:,4:]>g.reshape(10,6)[:,:2],axis=0))
        synthetic=np.array([brentq(lambda a:time(a)[i]-y[i]-delta.mean(),.6,1.) for i in range(60)])
        print('synthetic',np.round([spearmanr(W[j::6],synthetic[j::6]).statistic for j in range(6)],3),
              np.sum(synthetic.reshape(10,6)[:,4:]>synthetic.reshape(10,6)[:,:2],axis=0))
        for split,tests in folds.items():
            errors={}
            for test in tests:
                tr=~test
                assert not np.any(test&tr)
                assert c+delta[tr].mean()>2000
                const=minimize_scalar(lambda a:rms((time(a)-y-delta)[tr]),bounds=(.6,1.2),method='bounded').x
                gains={'base':one,'constant':one*const}
                shifts={'clock':one*delta[tr].mean()}
                gains['synthetic_fit']=np.array([brentq(lambda a:time(a)[i]-y[i]-delta[tr].mean(),.6,1.) for i in range(60)])
                for name,cols in features.items():
                    A=np.column_stack(cols)
                    def predict(z):
                        coef,_,rank,_=np.linalg.lstsq(A[tr],z[tr],rcond=None)
                        assert rank==A.shape[1]
                        return A@coef
                    gains[name]=1-np.exp(predict(np.log(1-g)))
                    if name in ['WD','interaction']:shifts['time_'+name]=predict(delta)
                for name in [*gains,*shifts]:
                    shift=time(gains[name])-y if name in gains else shifts[name]
                    err=shift-delta
                    errors.setdefault(name,[]).append(rms(err[test]))
                    for i in np.flatnonzero(test):
                        out.writerow([c,split,name,*labels[i],g[i],gains[name][i] if name in gains else '',Y[i]-X[i],y[i]-x[i]+c+shift[i],err[i]])
            print(split,len(tests[0].nonzero()[0]),{k:float(round(rms(np.array(v)),1)) for k,v in errors.items()})
            if split=='offset':print(np.round(errors['interaction'],1),np.round(errors['WD'],1),np.round(errors['clock'],1))



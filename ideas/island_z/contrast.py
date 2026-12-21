"""Independent clock/width checks and first vs second moment prediction."""
import csv
import numpy as np
from probe import (CHANNELS, DATA, HERE, MODES, WIDTHS, coupling, model,
                   moments, speed, witness, write)


def inverse_velocity(w,ch):
    return 1/speed(model(ch),w)


def loading(w,ch):
    # V*(2/W + C'/C) - V'. All initial widths are above the efficiency jump.
    def log_gain(x):
        return np.log(x*x*coupling(x)*inverse_velocity(x,ch))
    def slope(h):
        return (log_gain(w+h)-log_gain(w-h))/(2*h*inverse_velocity(w,ch))
    assert abs(slope(1e-6)-slope(2e-6))<1e-8
    return slope(1e-6)


def predictions():
    a,k,z=moments(MODES)
    b=witness(z,[a,k])
    z1=z@b
    z2=(z/np.arange(1.,len(b)+1)**2)@b
    print('Z1 Z2',z1,z2)
    out=[]
    with (HERE/'sweep.csv').open() as f:
        for r in csv.DictReader(f):
            w=float(r['width_mm'])*.001
            ch=r['channel']
            tau=float(r['tau1_s'])
            t=float(r['gap_us'])*1e-6
            alpha=loading(w,ch)
            fast=2*tau*coupling(w)*z1
            second=fast-2*tau**2*coupling(w)*alpha*z2
            observed=t/inverse_velocity(w,ch)
            out.append(dict(chi_m2_s=float(r['chi_m2_s']), width_mm=r['width_mm'],
                            channel=ch, alpha_per_s=alpha, equivalent_nm=1e9*observed,
                            first_nm=1e9*fast, second_nm=1e9*second))
    write('contrast.csv',out)
    for chi in sorted(set(r['chi_m2_s'] for r in out)):
        group=[r for r in out if r['chi_m2_s']==chi]
        errors=[max(abs(r[key]/r['equivalent_nm']-1) for r in group)
                for key in ('first_nm','second_nm')]
        print('chi, max rel. errors 1 and 2 (%)',chi,np.array(errors)*100)
    # Eliminate all odd moments of first order except Z2 for the matched-Z pair.
    with (HERE/'counterexample.csv').open() as f:
        for r in csv.DictReader(f):
            chi=float(r['chi_m2_s'])
            w=.145
            tau=w*w/(4*np.pi**2*chi)
            b2=np.array([float(r['b'+str(j)]) for j in range(1,7)])
            pred=-1e6*tau**2*coupling(w)*loading(w,'A0')*inverse_velocity(w,'A0')*(
                z/np.arange(1.,7.)**2@b2)
            print('Matched Z1: chi, half gap, 2nd prediction (us)',
                  chi, float(r['half_gap_us']),pred)


def printed():
    # The simplified hypothesis predicts d_ij = c + D_i / V_ij. This is
    # an exploratory local diagnostic. Its slopes come from the reduced MRE.
    data={(float(r['w0_m']),int(r['delay_seconds']),s+str(round(
        100*float(r['offset_m'])))):float(r['t'+s+'_pub_seconds'])
          for r in DATA for s in 'AB'}
    y=np.array([[data[w,2,ch]-data[w,0,ch] for ch in CHANNELS] for w in WIDTHS])
    slopes=np.array([[inverse_velocity(w,ch) for ch in CHANNELS] for w in WIDTHS])
    original=np.array([[data[w,0,ch] for ch in CHANNELS] for w in WIDTHS])
    empirical=np.gradient(original,WIDTHS,axis=0,edge_order=1)
    assert np.all(empirical>0)
    result=[]
    for name,X in (('MRE',slopes),('table_secants',empirical)):
        def project(Y):
            return (X*Y).sum(axis=1,keepdims=True)/(X*X).sum(axis=1,keepdims=True)
        q=np.ones_like(y)-X*project(np.ones_like(y))
        free=np.clip((y*q).sum()/(q*q).sum(),0,2)
        for label,c in (('zero',0.),('wait',2.),('free',free)):
            d=project(y-c)
            e=y-c-X*d
            if label == 'free':
                # Independent least-squares check with one shared column.
                from scipy.optimize import lsq_linear
                mat=np.zeros((y.size,1+len(WIDTHS)))
                mat[:,0]=1
                mat[np.arange(y.size),1+np.repeat(np.arange(len(WIDTHS)),len(CHANNELS))]=X.ravel()
                fit=lsq_linear(mat,y.ravel(),bounds=(np.r_[0.,np.full(len(WIDTHS),-np.inf)],
                               np.r_[2.,np.full(len(WIDTHS),np.inf)]))
                assert fit.success and np.max(abs(mat@fit.x-(c+X*d).ravel())) < 1.e-8
            print(name,label,'c(s)',c,'RMS(ms)',1e3*np.sqrt(np.mean(e*e)),
                  'peak abs(ms)',1e3*abs(e).max(),'max D(mm)',1e3*abs(d).max())
            for i,w in enumerate(WIDTHS):
                for j,ch in enumerate(CHANNELS):
                    result.append(dict(slope=name,clock=label,width_mm=round(1000*w,4),
                                    channel=ch,offset_s=c,slope_s_per_m=X[i,j],
                                    observed_Y_minus_X_s=y[i,j],
                                    equivalent_mm=1e3*(y[i,j]-c)/X[i,j],
                                    fitted_common_mm=1e3*d[i,0],residual_ms=1e3*e[i,j]))
    write('published.csv',result)


if __name__=='__main__':
    predictions()
    printed()

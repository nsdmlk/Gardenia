"""Gardenia: synthetic common actuation. SI units internally."""
import csv, math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.fft import dct
from itertools import product
out=Path(__file__).resolve().parent
ref=.1247**2/(np.pi**2*.001)
P=[.25,.5,1.,1.5,2.]
W=[50.,60.,80.,100.,124.7,140.,160.]
D=[.1,.2,.3,.5,1.,ref,2.,3.]
O=[0.,5.,10.,15.,20.]
T=[.1,.5,1.,2.,5.]
nf,ns=88400.,15200.
d=.01904
q=4.365363490834583
C=(1/ns-1/nf)**(-1)/(1-np.exp(-1))
tau=1021.7582426484306
target=2/np.pi
def write(name,data):
    with open(out/name,'w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=data[0].keys(), lineterminator='\n')
        writer.writeheader();writer.writerows(data)
def mre(w):
    rs=1.9/math.sqrt(6)
    btheta=rs*5.51/(1.5*6.2)
    classical=-3/rs-w/(2.44*1.9**2)
    bs=math.sqrt(rs/6.2)*.5/w*(w*w/(w*w+(.01*rs)**2)
           +w*w/(w*w+28*(.02*rs)**2)-(.015*rs/w)**2)
    y=w/d
    eff=.07*y*y+(.34-.07*y*y)*np.exp(-1/y)
    current=math.pi**1.5*rs*d*110200
    cd=16/math.pi*4*math.pi*1e-7*current*eff/(rs*btheta*w*w)
    return rs**2*(classical+bs)/tau,rs**2*cd/tau
def beam(W0,ofs,x):
    return W0/(2*d*np.sqrt(np.pi))*(np.exp(-((x*W0*.5-ofs)/d)**2)+np.exp(-((x*W0*.5+ofs)/d)**2))
def modes(W0,chi,x):
    n=np.arange(1,401,2)
    k=n*np.pi/2
    ell=(-1.)**np.arange(len(n))/k
    def raw(s):
        return 2*ell*np.sinc(k*(1-s)/np.pi)*np.exp(-1e-5*chi*(np.pi*n/W0)**2)
    def norm(s):
        b=raw(s)
        return b/b.sum()
    def mean(s):
        return norm(s)@ell
    lo,hi=mean(0.),mean(1.)
    assert lo<target<hi,(W0,chi,lo,hi)
    z=brentq(lambda s:mean(s)-target,0.,1.,xtol=1.e-14)
    v=(target-lo)/(hi-lo)
    low=(1-v)*norm(0.)+v*norm(1.)
    high=norm(z)
    assert abs(low@ell-target)<1e-12 and abs(high@ell-target)<1e-12
    b=np.cos(np.outer(k,x))
    flat,tent,mix,cap=np.array([norm(1.),norm(0.),low,high])@b
    # Pointwise enclosures for fixed peak and radial mean. No monotone beam assumed.
    lower=np.maximum(tent,1-(1-target)/(2*(1-x)))
    upper=np.minimum(flat,2*target-x)
    assert np.all(lower<=np.minimum(mix,cap)+1.e-10) and np.all(upper>=np.maximum(mix,cap)-1.e-10)
    cos=np.cos(k[0]*x)
    B=W0*1.8/2
    def slope(s):
        return .05/((1-s)*raw(s).sum())
    if slope(0.)<B:
        s=brentq(lambda s:slope(s)-B,0.,1.-1.e-7)
        limited=norm(s)@b
    else:
        s=-1; limited=tent # no results reported if infeasible
    return .05*np.array([0*flat,flat,tent,mix,cap,lower,upper,.2*cos,cos,limited]),s
names=['cold','flat','tent','mix','cap','lower','upper','cos1','cos5','limited']
pairs={'width':(0,1),'peak':(2,1),'mean_pair':(3,4),'mean_outer':(5,6),'smooth':(7,8),'slope_width':(0,9),'slope_peak':(2,9)}
def stats(vals):
    res={}
    for name,(i,j) in pairs.items():
        lo,hi=np.minimum(vals[:,i],vals[:,j]),np.maximum(vals[:,i],vals[:,j])
        res[name+'_nm']=hi-lo
        res[name+'_pct']=100*(hi-lo)/(hi+lo)
    return res
def factors(z):
    h=np.expm1(z)
    return 1+h,h/z,(h-z)/z**2
def scan(mm,chi,settings,nx=96,N=500,extra=None):
    W0=mm*.001
    params=np.asarray(settings)
    x=(np.arange(nx)+.5)/nx
    k=(np.arange(nx)+.5)*np.pi
    initial,s=modes(W0,chi,x) if extra is None else (extra(x),-1)
    n=len(initial)
    dt=.005/N
    p=np.repeat(params[:,0],n)
    delta=.001*np.repeat(params[:,1],n)
    alignment=np.exp(-(delta/d)**2)
    shape=beam(W0,delta[:,None],x)
    e,a,b=factors(-dt*np.array([nf,ns]))
    E,A,B=factors(-dt*4*chi/W0**2*k**2)
    def tr(v):
        return dct(v,type=4,norm="ortho",axis=1)
    def absorb(u):
        return shape*(-np.expm1(-np.exp(8*u)))
    theta=np.tile(initial,(len(params),1))
    mx=theta.max(axis=1)
    y=tr(theta)
    cur=np.zeros((len(p),2))
    dx=np.zeros(len(p))
    off=0.
    dep=absorb(theta)
    hq=dt*q/W0*p[:,None]
    data=[]
    for i in range(1,N+1):
        star=E*y+hq*A*tr(dep)
        dep1=absorb(tr(star))
        y=star+hq*B*tr(dep1-dep)
        theta=tr(y)
        mx=np.maximum(mx,theta.max(axis=1))
        dep1=absorb(theta)
        j=e*cur+dt*C*np.array([-1,1])*p[:,None]*(a*dep.mean(1)[:,None]+b*(dep1-dep).mean(1)[:,None])
        f,K=mre(W0+dx)
        v=f-K*alignment*cur.sum(1)
        f1,K1=mre(W0+dx+dt*v)
        dx+=dt*.5*(v+f1-K1*alignment*j.sum(1))
        fo=mre(W0+off)[0]
        off+=dt*.5*(fo+mre(W0+off+dt*fo)[0])
        dep,cur=dep1,j
        if i in (N//50,N//10,N//5,2*N//5,N):
            assert min(W0+dx)>2*d and np.all(dx<off)
            G=1e9*(off-dx.reshape(-1,n))
            if extra is not None:
                data.append(G)
                continue
            r=stats(G)
            for l,(ratio,offset) in enumerate(params):
                row=dict(W_mm=mm,chi=chi,power=ratio,offset_mm=offset,ms=round(1000*dt*i,4),
                    tau_ms=1000*W0**2/(np.pi**2*chi),max_theta_pct=100*mx[l*n:(l+1)*n].max(),
                    drift_pct=100*abs(dx[l*n:(l+1)*n]).max()/W0,slope_cut=s)
                row.update({name+'_gain_nm':v for name,v in zip(names,G[l])})
                row.update({k:v[l] for k,v in r.items()})
                if s<0:
                    for col in row:
                        if col.startswith(('limited_','slope_width','slope_peak')):row[col]=''
                data.append(row)
    return data
if __name__=='__main__':
    data=[]
    for mm in W:
        for chi in D:
            data.extend(scan(mm,chi,list(product(P,O))))
        print(mm,len(data),flush=True)
    write('scan.csv',data)

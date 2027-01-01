"""Width envelopes, Gardenia thermal extension. SI units, x in [0,1].
Run python -B bounds.py. No network or Gardenia checkout required.
Equations and constants from nsdmlk/Gardenia b17bef3, scenario A, centered.
"""
from pathlib import Path
import csv,math
from fractions import Fraction as R
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp

from scipy.optimize import brentq, minimize_scalar
out=Path(__file__).resolve().parent
W0=.1247
d=.01904
q=4.365363490834583
tau=1021.7582426484306
nf,ns=88400.,15200.
kappa=4/(np.pi**2*.001)
a=.05
def F(x):
    return -np.expm1(-np.exp(8*x))
def F1(x):
    z=np.exp(8*x)
    return 8*z*np.exp(-z)
def F2(x):
    return 8*(1-np.exp(8*x))*F1(x)
C=(1/ns-1/nf)**(-1)/F(0.)
def mre(w):
    # Local epsilon, unit lengths and Gaussian centered current, W/d>2.
    rs=1.9/math.sqrt(6)
    btheta=rs*5.51/(1.5*6.2)
    classical=-3/rs-w/(2.44*1.9**2)
    bs=math.sqrt(rs/6.2)*.5/w*(w*w/(w*w+(.01*rs)**2)
           +w*w/(w*w+28*(.02*rs)**2)-(.015*rs/w)**2)
    y=w/d
    assert y>2
    eff=.07*y*y+(.34-.07*y*y)*math.exp(-1/y)
    current=math.pi**1.5*rs*d*110200
    cd=16/math.pi*4*math.pi*1e-7*current*eff/(rs*btheta*w*w)
    return rs**2*(classical+bs)/tau,rs**2*cd/tau
def grid(n,m):
    z,w=roots_legendre(m)
    x,w=(z+1)/2,w/2
    modes=2*np.arange(n)+1
    B=np.cos(np.outer(x,np.pi/2*modes))
    b=W0/(d*np.sqrt(np.pi))*np.exp(-(x*W0/(2*d))**2)
    return modes,B,w,b
Tpre=.01 # ms
def controls(N,pre=Tpre,avg=2/np.pi):
    n=np.arange(1,2*N,2)
    k=n*np.pi/2
    ell=(-1.)**np.arange(N)/k
    def raw(s):
        return 2*ell*np.sinc(k*(1-s)/np.pi)*np.exp(-pre*n*n)
    def norm(s):
        b=raw(s)
        return b/b.sum()
    def mean(s):
        return norm(s)@ell
    lo,hi=mean(0.),mean(1.)
    z=brentq(lambda s:mean(s)-avg,0.,1.,xtol=1.e-14)
    v=(avg-lo)/(hi-lo)
    low=(1-v)*norm(0.)+v*norm(1.)
    high=norm(z)
    assert abs(low@ell-avg)<1e-12 and abs(high@ell-avg)<1e-12
    # Smooth preparations at t=-pre. The first is obtained from
    # -f'' = exp(-(x/0.125)^2) and the other is 1-x^4.
    m0,B,w,_=grid(N,384)
    x=(1+roots_legendre(384)[0])/2
    g=2*((w*np.exp(-(x/.125)**2))@B)/k**2
    p=2*((w*(1-x**4))@B)
    def cool(c):
        y=c*np.exp(-pre*n*n)
        return y/y.sum()
    l,r=cool(g),cool(p)
    frac=(avg-l@ell)/((r-l)@ell)
    smix=(1-frac)*l+frac*r
    if pre==.01 and avg==2/np.pi: assert 0<frac<1
    base=np.eye(N)[0]
    # Optional radial slope cap at the beginning of free pre-cooling.
    Bmax=1.8*W0/2
    def slope(s):
        return a/((1-s)*raw(s).sum())
    sB=brentq(lambda s:slope(s)-Bmax,0,1-1.e-6)
    def mix(t):
        return (avg-lo)/(mean(t)-lo)
    tB=brentq(lambda t:slope(0)+mix(t)*(slope(t)-slope(0))-Bmax,z,1-1.e-6)
    bounded=(1-mix(tB))*norm(0.)+mix(tB)*norm(tB)
    assert abs(bounded@ell-avg)<1e-12
    return np.array([0*low,norm(1.),norm(0.),low,high,smix,base,.2*base,l,r,norm(sB),bounded]),(lo,hi,z,v,frac,sB,tB,mix(tB))
names=['cold','flat','tent','mix','cap','smooth_mix','cos','cool_cos','narrow','quartic','slope_top','slope_mix']
pairs=[('width',0,1),('peak',2,1),('peak_mean',3,4),('smooth_mean',5,6),('smooth_amp',7,6),('smooth_peak',8,9),('width_bound',0,10),('peak_bound',2,10),('mean_bound',11,4)]
def solve(N=48,power=1.,amp=.05,pre=.01,avg=2/np.pi,method='Radau',end=.005):
    modes,B,w,b=grid(N,4*N)
    rows,info=controls(N,pre,avg)
    rate=1000*modes**2
    def rhs(t,y):
        j1,j2,dx=y[-3:]
        Fw,K=mre(W0+dx)
        dep=w*b*F(B@y[:N])
        heat=-rate*y[:N]+2*q*power/W0*(dep@B)
        S=C*power*dep.sum()
        return np.r_[heat,-S-nf*j1,S-ns*j2,Fw-K*(j1+j2)]
    def jac(t,y):
        j1,j2,dx=y[-3:]
        D=w*b*F1(B@y[:N])
        A=np.zeros((N+3,N+3))
        A[:N,:N]=2*q*power/W0*(B.T*D)@B-np.diag(rate)
        A[N,:N]=-C*power*D@B
        A[N+1,:N]=-A[N,:N]
        A[N,N]=-nf;A[N+1,N+1]=-ns
        A[-1,-3:-1]=-mre(W0+dx)[1]
        A[-1,-1]=(rhs(t,y+unit)[-1]-rhs(t,y-unit)[-1])/2e-7
        return A
    unit=np.zeros(N+3);unit[-1]=1e-7
    solutions=[]
    for r in rows:
        sol=solve_ivp(rhs,[0,end],np.r_[amp*r,0.,0.,0.],method=method,
             jac=jac,dense_output=True,rtol=3e-10,atol=2e-14,max_step=5e-5)
        assert sol.success
        solutions.append(sol.sol)
    return rows,info,solutions
def evaluate(sol,ms):
    return np.array([s(np.asarray(ms)*.001)[-1] for s in sol])
def write(name,items):
    with open(out/name,'w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=items[0].keys(), lineterminator='\n')
        writer.writeheader();writer.writerows(items)
def curves(sols,ts):
    X=evaluate(sols,ts)
    off=solve_ivp(lambda t,y:[mre(W0+y[0])[0]],(0,.005),[0.],rtol=1.e-11,atol=1.e-15,t_eval=ts*.001).y[0]
    return 1e9*(off-X)
def series():
    data=[]
    for N,solver,power in [(24,'BDF',1.),(48,'Radau',1.),(72,'Radau',1.),(48,'BDF',.5),(48,'BDF',2.)]:
        rows,info,sol=solve(N,power,method=solver)
        print(N,solver,power,info)
        ts=np.array([.1,.5,1.,2.,5.])
        gains=curves(sol,ts)
        for label,i,j in pairs:
            dif=gains[j]-gains[i]
            print(label,np.round(dif,5))
            for t,lo,hi in zip(ts,gains[i],gains[j]):
                data.append(dict(N=N,method=solver,power=power,group=label,ms=t,
                                 gain_low_nm=lo,gain_high_nm=hi,gap_nm=hi-lo,
                                 minimax_nm=(hi-lo)/2,relative_minimax_pct=100*(hi-lo)/(hi+lo)))
        if N==72:
            xx=np.linspace(0,1,401)
            Y=.05*(np.cos(np.outer(xx,np.pi/2*(2*np.arange(N)+1)))@rows.T)
            write("profiles.csv",[dict(x=x,**dict(zip(names,v))) for x,v in zip(xx,Y)])
            tt=np.linspace(0,5,251)
            X=curves(sol,tt)
            write("trajectories.csv",[dict(ms=t,**dict(zip(names,v))) for t,v in zip(tt,X.T)])
            np.testing.assert_allclose(X[4,-1]-X[3,-1],50.138184,atol=1e-4)
            np.testing.assert_allclose(X[1,-1]-X[0,-1],1347.537537,atol=1e-4)
            print("5 ms gains",X[:,-1])
    write('results.csv',data)
if __name__=="__main__":series()

"""Independent cell-centred moving-domain method of lines. Numerical only."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
pi=np.pi
s=1.9/np.sqrt(6); h=s*s/1021.7582426484306
a=(s/100)**2;b=28*(s/50)**2
C=h*16/pi*4*pi*1e-7*pi**1.5*110200/(s*5.51/(1.5*6.2))
F0=1-np.exp(-1)
def free(w):
    return h*(-3/s-w/(2.44*1.9**2)+np.sqrt(s/6.2)/2*(w/(w*w+a)+w/(w*w+b)-(.015*s)**2/w**3))
U=brentq(free,.016,.017,xtol=1e-15)
from scipy.linalg import solve_banded
def trial(n,method,hot,edge,frac=.25,core=.1,mid=.006,sweep=1):
    # Half domain z=2s/W. The conservative FV unknown is W theta.
    m=round((1-frac)*n)
    assert abs((1-frac)*n-m)<1e-8
    h0=1/n
    k=np.where(np.arange(n)<m,core,edge)
    kf=np.r_[0.,2*k[1:]*k[:-1]/(k[1:]+k[:-1]),edge]
    A=.0072 if hot else .0001
    w0=U+3e-6
    fv=method=='FV'
    x=(np.arange(n)+.5)*h0
    z=np.arange(n+1)*h0
    band=np.ones((3,n))*h0/6
    band[1]*=4;band[1,0]/=2
    def avg(a):return (a[1:]+a[:-1])/2
    Y=np.r_[w0*A*np.cos(pi*x/2) if fv else A*np.cos(pi*z[:-1]/2),w0,0.,0.,0.,0.,np.zeros(3)]
    def rhs(t,y):
        w,j1,j2,total,ledger=y[-8:-3]
        dw=free(w)-C*(.102/w+.07/d-.021*w/d**2)*np.exp(-(off/d)**2)*j2
        th=y[:-8]/w if fv else np.r_[y[:-8],0.]
        def src(z0,T):
            g=(np.exp(-((z0*w/2-off)/d)**2)+np.exp(-((z0*w/2+off)/d)**2))/2
            return g*(-np.expm1(-np.exp(8*T)))/(d*np.sqrt(pi))
        q=4.365363490834583
        def obs(xx,T):
            sig=.015/np.sqrt(8*np.log(2))
            delta=np.array([-.025,0,.025])[:,None]-.004
            return w/2*sum(np.mean(T*np.exp(-.5*((xx*w/2+sign*delta)/sig)**2),axis=1) for sign in [-1,1])/(sig*np.sqrt(2*pi))
        if fv:
            meas=obs(x,th) if True else np.zeros(3)
            S=src(x,th)
            absorb=w*S.mean()
            flux=4/w*kf*np.diff(np.r_[th[0],th,-th[-1]])*n+dw*z*np.r_[th[0],avg(th),0.]
            temp=n*np.diff(flux)+w*p*q*S
            massdot=flux[-1]+p*q*absorb
            assert abs(temp.mean()-massdot)<1e-9
        else:
            # continuous P1, consistent mass, two Gauss points on each element
            grad=n*np.diff(th)
            flux=4*k*grad/w**2
            load=np.diff(np.r_[0.,flux])
            absorb=0.;meas=np.zeros(3)
            for r in [.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)]:
                xx=z[:-1]+r*h0
                meas+=obs(xx,th[:-1]+r*h0*grad)/2
                S=src(xx,th[:-1]+r*h0*grad)
                absorb+=w*S.mean()/2
                b=h0/2*(dw/w*xx*grad+p*q*S)
                load+=(1-r)*b
                load[1:]+=r*b[:-1]
            temp=solve_banded((1,1),band,load,check_finite=False)
            massdot=0.
        return np.r_[temp,dw,88400*(p*absorb/F0-j1),15200*(j1-j2),100*a*absorb/1e-5 if p else 0.,massdot,meas*(1+np.cos(2*np.pi*2000*(t+start)))/2]
    ts=[0,mid,.048];out=[]
    init=Y[:-8].mean()
    residual=0.
    samples=[]
    for i,t in enumerate(ts):
        tt=t*1e3
        d,off,a=(16,.025*tt-.6,1.) if hot else (16+.025*tt,3.98+.02125*tt,1.05-.001*tt)
        d=(30+sweep*(d-30))/1000;off=(5+sweep*(off-5))/1000;a=.95+sweep*(a-.95)
        for p,dt in [(.095,1e-5),(0.,ts[i+1]-t-1e-5 if i<2 else 0.)]:
            if dt<=0:continue
            Y[-5]=0.
            start=t+(0 if p else 1e-5)
            sol=solve_ivp(rhs,(0,dt),Y,method='BDF',dense_output=True,max_step=3e-5,atol=1e-14,rtol=3e-9)
            assert sol.success
            samples.extend(sol.sol(np.arange(1,round(dt/1e-5)+1)*1e-5)[-2])
            Y=sol.y[:,-1].copy()
            if fv:residual=max(residual,abs(Y[:-8].mean()-init-Y[-4])/init)
            if p:out.append(Y[-5])
    assert residual<1e-8
    r=mid/.048
    return (1-r)*out[0]-out[1]+r*out[2],np.diff(np.r_[0,samples[:4800]])/1e-5
if __name__=='__main__':
 from filters import inv,dt,B,req
 for n,method in [(32,'FV'),(64,'FV'),(64,'FE')]:
    for c,edge in [(.4,.4),(.1,.0001)]:
        a,x=trial(n,method,True,edge,core=c,sweep=0)
        b,y=trial(n,method,False,edge,core=c,sweep=0)
        t=np.arange(len(x))*dt
        V=np.c_[x-y,np.ones(len(t)),t]
        G=V.T@inv(V)*B*dt
        vals=[np.sqrt(G[0,0]),np.sqrt(G[0,0]-G[0,1:]@np.linalg.solve(G[1:,1:],G[1:,0]))]
        print(n,method,c,edge,*vals,a-b,flush=True)
        if c==.4:assert vals[0]<.506 and abs(a-b)<.36

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal,solve_banded
from scipy.stats import norm
from scipy.optimize import brentq
W=.016509985165
dt=1e-5;B=300e6;freq=2000;om=2*np.pi*freq
sig=.015/np.sqrt(8*np.log(2));delta=.0071
req=2*norm.isf(.05)
def gauss(x,e):return np.exp(-.5*((x-e)/sig)**2)/(np.sqrt(2*np.pi)*sig)
def spatial(e):return quad(lambda x:np.cos(np.pi*x/W)*gauss(x,e),-W/2,W/2)[0]
def modes(c,e,edge=None,n=128):
 if edge is None:return np.array([np.pi**2*c/W**2]),np.array([spatial(e)])
 h=W/(2*n);x=(np.arange(n)+.5)*h
 k=np.where(x<.75*W/2,c,edge)
 face=2*k[1:]*k[:-1]/(k[1:]+k[:-1])
 a,V=eigh_tridiagonal((np.r_[0,face]+np.r_[face,2*edge])/h**2,-face/h**2)
 v=(V.T@np.cos(np.pi*x/W))*(V.T@(gauss(x,e)+gauss(x,-e)))*h
 return a,v
def design(m,N,period=dt,omega=om):
 a,v=m;t=np.arange(N)*period
 def avg(freq):
    z=(-a+1j*freq)*period
    return np.exp(np.outer(t/period,z))@(v*np.expm1(z)/z)
 b=avg(0).real/2;u=avg(omega)/2
 return np.c_[b,u.real,u.imag,np.ones(N),t+.5*period]
def inv(X,rho=np.exp(-dt/.0001),eta=.25):
 # (I+eta R)^-1 using tridiagonal precision of R
 n=len(X);d=1-rho**2
 ab=np.full((3,n),-rho/d)
 ab[1]=(1+rho**2)/d+eta
 ab[1,[0,-1]]=1/d+eta
 return X-eta*solve_banded((1,1),ab,X)
def calc(m,N,eta=.25):
 X=design(m,N);Y=inv(X,eta=eta)
 gram=X.T@Y*B*dt
 s=X[:,0]+X[:,1]
 def resid(h,cols):
    return h-gram[:,cols]@np.linalg.solve(gram[np.ix_(cols,cols)],h[cols])
 a=np.array([1.,1,0,0,0])
 d0=np.sqrt(a@gram@a)*delta
 d1=np.sqrt(a@resid(gram@a,[3,4]))*delta
 d2=np.sqrt(max(0,resid(gram[:,0],[1,2,3,4])[0]))*delta
 j=np.arange(N)
 avg=s.sum()*delta*np.sqrt(B*dt/(N+eta*(N+2*np.sum((N-j[1:])*np.exp(-dt*j[1:]/.0001)))))
 return np.array([avg,d0,d1,d2])
def need(d):return int(np.ceil((req/d)**2))
def first(m,mult,col,maximum=4800):
 lo=5;hi=maximum
 if calc(m,hi)[col]*np.sqrt(mult)<req:return None
 while lo<hi:
    j=(lo+hi)//2
    if calc(m,j)[col]*np.sqrt(mult)>=req:hi=j
    else:lo=j+1
 return lo
if __name__=='__main__':
 for ch in [.4,.1,.01]:
    tau=W**2/(np.pi**2*ch)
    d=delta*spatial(0)*np.sqrt(B*tau/2)
    print('no rotation continuous',ch,tau,d,need(d),B*(req/d)**2)
 for c,edge in [(.4,None),(.1,None),(.01,None),(.1,.0001)]:
    m=modes(c,.004,edge)
    print('c edge tau',c,edge,1/m[0][0])
    for N in [10,50,100,600,4800]:
        d=calc(m,N)
        print(N,*np.round(d,6),'n',*[need(v) for v in d[1:]])
    print('white',calc(m,4800,0))
    print('10us',sum(design(m,1)[0,:2])*delta*np.sqrt(B*dt/1.25))
    if edge:
        for mult in [1,2,4,8,16]:
            print('first window',mult,[first(m,mult,i) for i in (1,2,3)])
 for n in [32,64,128,256]:
    m=modes(.1,.004,.0001,n)
    print('grid',n,1/m[0][0],calc(m,4800))

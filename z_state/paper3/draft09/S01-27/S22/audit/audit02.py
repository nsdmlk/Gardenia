"""DRAFT02. Independent cell-centred thermal solves and diagnostic stress tests.
Run OPENBLAS_NUM_THREADS=1 python3 audit02.py. No study modules imported.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import ndtr,ndtri
from scipy.stats import ncx2
from scipy.linalg import solve_toeplitz
from scipy.sparse.linalg import LinearOperator,cg
from scipy.linalg import matmul_toeplitz
pi=np.pi
d=.01904;r=1.9/np.sqrt(6);h=r*r/1021.7582426484306
F=lambda a:-np.expm1(-np.exp(8*a))
def f(w):
 return h*(-3/r-w/(2.44*1.9**2)+np.sqrt(r/6.2)*.5*(w/(w*w+.0001*r*r)+w/(w*w+.0112*r*r)-.000225*r*r/w**3))
def K(w):
 z=w/d
 return 16/pi*4*pi*1e-7*pi**1.5*d*110200/(r*5.51/9.3)*h/w**2*(.07*z*z+(.34-.07*z*z)*(.3*z if z<2 else np.exp(-1/z)))
U=brentq(f,.016,.017,xtol=1e-17)
def width(n,offset,amp,p,shape=False):
 w=U+offset*1e-9 if not shape else .1247
 chi=.1 if not shape else w**2/(pi*pi*.001)
 x=(np.arange(n)+.5)/n
 b=w/(d*np.sqrt(pi))*np.exp(-(w*x/(2*d))**2)
 c=lambda k:np.cos(k*pi*x/2)
 y=amp*c(1) if not shape else .05*(c(1)+amp*.001*(2*c(1)+3*c(3)-5*c(5)))
 def rhs(t,z):
  a=z[:-3];j,l,v=z[-3:]
  g=b*F(a)
  flux=np.r_[0,np.diff(a),-2*a[-1]]
  return np.r_[4*chi*(n/w)**2*np.diff(flux)+p*4.365363490834583/w*g,
      88400*(p*g.mean()/F(0)-j),15200*(j-l),1e9*(f(w+v*1e-9)-K(w+v*1e-9)*l)]
 def solve(fun,T,y):
  a=solve_ivp(fun,[0,T],y,method='BDF',rtol=2e-10,atol=2e-13)
  assert a.success
  return a.y[:,-1]
 z=solve(rhs,.001 if shape else .0001,np.r_[y,0.,0.,0.])
 if shape:return z[-1]
 def tail(t,z):
  j,l,v=z
  return [-88400*j,15200*(j-l),1e9*(f(w+v*1e-9)-K(w+v*1e-9)*l)]
 return offset+solve(tail,.0029,z[-3:])[-1]
for n in [32,64,128,256]:
 delta=width(n,0,1,1,True)-width(n,0,-1,1,True)
 print('FV 1ms nm',n,delta)
 if n==256:assert abs(delta+2.610307)<.0001
 for p in [.099,.100,.1002]:
  roots=[brentq(lambda w:width(n,w,a,p),190,225,xtol=1e-6) for a in [.00002,.009]]
  print('3ms offsets nm',n,p,*roots,roots[1]-roots[0],flush=True)
  assert roots[0]<207.32 and roots[1]>208.15
# New verification of the external-reference result for selected offsets using
# exact detuned bin averages and an iterative precision solve.
N=4800;dt=.00001;t=np.arange(N)*dt
W=.016509985165; sig=.015/np.sqrt(8*np.log(2))
col=(np.eye(1,N)[0]+.25*np.exp(-t/.0001))/3000
op=LinearOperator((N,N),matvec=lambda v:matmul_toeplitz(col,v),dtype=float)
def precision(x):
 z,code=cg(op,x,rtol=1e-12);assert not code;return z
for n in [64,128,256]:
 dx=W/2/n;x=dx*(np.arange(n)+.5);k=np.where(x<3*W/8,.1,.0001)
 A=np.diff(np.eye(n),axis=0)
 M=A.T@np.diag(2/(1/k[1:]+1/k[:-1]))@A
 M[-1,-1]+=2*k[-1]
 lam,V=np.linalg.eigh(M/dx**2)
 def B(e):
  return (sum(np.exp(-.5*((x+j*e)/sig)**2) for j in [-1,1])*dx/(np.sqrt(2*pi)*sig)@V)*(V.T@np.cos(pi*x/W))
 def modes(f):
  z=-lam+2j*pi*f
  return np.exp(np.outer(t,z))*np.expm1(z*dt)/(z*dt)/2*np.exp(-2j*pi*f*.024)
 dc=modes(0).real; ac=modes(2000).real
 weights=[]
 for e in [-.005,0,.005]:
  R=np.stack([np.ones(N),t,dc@B(e)],axis=1)
  Y=np.stack([precision(b) for b in R.T],axis=1)
  a=ac@B(e)
  weights.append(precision(a-R@np.linalg.solve(Y.T@R,Y.T@a)))
 weights=np.array(weights)
 weights/=np.sqrt(sum(b@(op@b) for b in weights))
 Kgrid=np.array([[B(e+s) for e in np.linspace(-.004,.004,41)] for s in [-.005,0,.005]])
 lo=np.inf;hi=-np.inf
 for f0 in np.linspace(1997,2003,13):
  zz=weights@modes(f0)
  for phase in np.linspace(-10,10,11):
   g=weights@dc+(zz*np.exp(1j*np.deg2rad(phase))).real
   values=np.einsum('ij,ikj->ik',g,Kgrid)
   lo=min(lo,.0072*(values.sum(axis=0)-.0001*abs(values).sum(axis=0)).min())
   hi=max(hi,.0001*(values.sum(axis=0)+.0001*abs(values).sum(axis=0)).max())
 print('detuning grid only',n,lo,hi,ndtr(ndtri(.95)+hi-lo))
 assert lo>3.4238 and hi<.05665
print('PASS')

"""S23 consistency check: P1 consistent mass + two-point Gauss per element.
Fixed-thickness barrier. Integrate rise only, SI. Same width law as S22."""
import numpy as np,csv
from sim import U,d,k,f,q
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.special import ndtr
from math import e
from multiprocessing import Pool
def trial(n,law,hot,scale):
 off=5606.500648419364
 B=1-1/e
 def absor(y):
  assert np.max(y)<.09
  if law=='linear':return B+(8/e)*y
  if law=='exp':return B*np.exp(8*y/(e-1))
  if law=='sat':return 1-np.exp(-8*y-1)
  assert law=='G8'
  return 1-np.exp(-np.exp(8*y))
 a=2*n//3
 u=np.arange(n+1)
 c=np.minimum(u/a,1.)
 h=U/8
 def mesh(w):
  return (w/2-h)*c+h*np.maximum(0,(u-a)/(n-a))
 chi=np.where(u[:-1]<a,.1,.025)
 w0=U+off*1e-9
 r0=mesh(w0)[:-1]
 modes=np.pi*np.arange(1,105,2)
 th=np.cos(np.outer(r0/w0,modes))@(4*1.799*w0/modes**2*np.exp(-1e-6*(modes/w0)**2)) if hot else 2e-5*np.cos(np.pi*r0/w0)
 s=np.array([1-1/np.sqrt(3),1+1/np.sqrt(3)])[:,None]/2
 def interp(v):return v[:-1]+s*np.diff(v)
 def rhs(t,z):
  j,I,x,J=z[-4:]
  w=U+x*1e-9
  wdot=f(w)-k(w)*I
  r=mesh(w)
  l=np.diff(r)
  T=np.r_[z[:-4],0.]
  g=np.diff(T)/l
  src=np.exp(-(interp(r)/d)**2)*absor(interp(T))/(d*np.sqrt(np.pi))
  A=src.sum(0)@l
  p=1.98*scale*t/1e-4
  load=(src*(p*q)+g*interp(c)*wdot/2)*l/2
  F=np.diff(np.r_[0,chi*g])+((1-s)*load).sum(0)+np.r_[0,(s*load).sum(0)[:-1]]
  M=np.array([np.r_[0,l[:-1]],2*(l+np.r_[0,l[:-1]]),np.r_[l[:-1],0]])/6
  return np.r_[solve_banded((1,1),M,F),15200*(p*A/B-j),88400*(j-I),1e9*wdot,2e8*t*A]
 sol=solve_ivp(rhs,(0,1e-4),np.r_[th,0,0,off,0],method='BDF',rtol=5e-10,atol=5e-14,max_step=1e-6)
 assert sol.success
 return 100*sol.y[-1,-1]
def row(arg):
 n,law=arg
 y=[trial(n,law,j,p) for j in (0,1) for p in (.99,1.,1.01)]
 gap=min(y[3:])-max(y[:3])
 return [n,law,*y,gap,ndtr((.2-gap)/.45)*100]
if __name__=='__main__':
 with Pool(4) as pool,open('fem.csv','w') as fp:
  w=csv.writer(fp)
  w.writerow('n law c99 c100 c101 h99 h100 h101 gap risk_pct'.split())
  for r in pool.imap(row,[(n,name) for n in [48,96,192] for name in ['G8','linear','exp','sat']]):
   w.writerow(r);fp.flush()

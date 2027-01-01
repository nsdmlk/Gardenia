"""Avoid subtracting the two integrated widths on nanosecond intervals.
Fixed spectral projection, differential ODE for width gap, explicit DOP853.
Use the same constants but a different time integrator from test28.py."""
import numpy as np, csv
from scipy.integrate import solve_ivp
from test28 import W,U,d,F,B,ns,nf,q,cases,law,write
def calc(w0,a,n):
 k=np.pi*(np.arange(n)+.5)
 lam=4*(.1 if w0==U else W*W/(np.pi**2*.001))*(k/w0)**2
 x,w=np.polynomial.legendre.leggauss(4*n);x=(x+1)/2;w=w/2
 E=np.cos(np.outer(x,k));P=2*E.T*w
 b=w0*np.exp(-(x*w0/(2*d))**2)/(d*np.sqrt(np.pi))
 init=np.zeros((n+2,2));init[:3,:]=a*(np.array([1,0,0])[:,None]+.001*np.outer([2,3,-5],[1,-1]))
 def rhs(t,y):
  T=y[:2*(n+2)].reshape(n+2,2)
  vals=E@T[:-2];Y=b[:,None]*F(vals)
  du=-lam[:,None]*T[:-2]+q/w0*P@Y
  j,J=T[-2:];rates=np.vstack([du,ns*(w@Y/B-j),nf*(j-J)])
  psi=np.expm1(1.5*np.log1p(vals));M=w@psi;N=(w*(1-2*x))@psi
  dw=[]
  for (r,z,linear,hel),(o,g) in zip(cases.values(),y[2*(n+2):].reshape(-1,2)):
   L=1.5*(w@vals) if linear else N if hel else M
   # x is the minus branch, g = W_plus - W_minus, in nm.
   wm=w0+o*1e-9
   fm,km=law(wm);fp,kp=law(wm+g*1e-9)
   vm=(fm-km*J[1]-z*L[1])/(1+r*M[1])
   dv=(fp-fm-(kp-km)*J[1]-kp*(J[0]-J[1])-z*(L[0]-L[1])-r*vm*(M[0]-M[1]))/(1+r*M[0])
   dw.extend([1e9*vm,1e9*dv])
  return 1e-9*np.r_[rates.ravel(),dw]
 y=np.r_[init.ravel(),np.zeros(2*len(cases))]
 sol=solve_ivp(rhs,(0.,20.),y,method='DOP853',rtol=1e-11,atol=1e-21,max_step=.5,t_eval=[1.,2.,10.,20.])
 assert sol.success
 for tag,v in zip(cases,sol.y[2*(n+2)+1::2]):
  ref=next(r for r in csv.DictReader(open('local.csv')) if abs(float(r['W_m'])-w0)<1e-12 and r['case']==tag)
  order=int(ref['order']);pred=float(ref['coeff_nm_per_us_k'])*.001**order
  old=next(float(r['gap_nm']) for r in csv.DictReader(open('step.csv')) if r['kind']=='SP' and int(r['n'])==n and float(r['t_us'])==.001 and abs(float(r['W_m'])-w0)<1e-12 and r['case']==tag)
  pp=np.log2(abs(v[1]/v[0]))
  print(w0,tag,n,pp,v[0]/pred,old/pred)
  assert abs(pp-order)<.025 and abs(v[0]/pred-1)<.02
  yield dict(W_m=w0,case=tag,n=n,order=order,observed_order=pp,leading_nm=pred,gap1ns_nm=v[0],gap2ns_nm=v[1],gap10ns_nm=v[2],gap20ns_nm=v[3],separate1ns_nm=old)
if __name__=='__main__':
 write('paired',[r for geom,amp in [(W,.05),(U,.009)] for n in [48,96] for r in calc(geom,amp,n)])
 print('PASS')

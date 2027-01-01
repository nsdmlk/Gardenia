"""S28 SI. Same fixed slab, prescribed powers and filters for each law.
Compare Galerkin and a physical-space finite volume method; leave the
S25 reference modules unchanged. Run from this folder, Python -B.
"""
import numpy as np, csv
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from prep import Aweights,law,F,U
from prep import D,delay,t0,B,d,q,ns,nf
from math import pi
xi=.001
# (rho, zeta in m/s, psi is linear, signed spatial weight)
cases={'base':(0.,0.,False,False),'lin':(0.,xi/1.5,True,False),
       'res':(1.,0.,False,False),'ohm':(0.,xi/1.5,False,False),
       'both':(1.,xi/1.5,False,False),'hel':(0.,xi/1.5,False,True),
       'mixed':(1.,xi/1.5,False,True)}
W=.1247
def field(T):
 return np.expm1(1.5*np.log1p(T))
def moments(x,w,y):
 l=w@y;g=field(y)
 return l,w@g,(w*(1-2*x))@g
def velocity(w,j,m,param):
 r,z,lin,sign=param
 f,k=law(w); L,N,H=m
 return (f-k*j-z*(1.5*L if lin else H if sign else N))/(1+r*N)
def write(name,rows):
 with open(name+'.csv','w',newline='') as a:
  w=csv.DictWriter(a,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def gauss(n):
 x,w=roots_legendre(n)
 return .5*(1+x),.5*w
def Atest(method,step,ng,series=None):
 # S24-A. identical initial W, not forced identical terminal W.
 x,w=gauss(ng)
 mode=np.array([1,3,5])
 E=np.cos(np.outer(x,mode)*pi/2)
 co=np.array([10,5,1])/16
 v=Aweights()[1][::-1]
 start=solve_ivp(lambda t,y:[law(W+y[0]*1.e-9)[0]*1.e9],(0,-t0),[0.],rtol=1e-12,atol=1e-12,method='DOP853').y[0,-1]
 yy=[];mm=[]
 for sign in [1,-1]:
  state=np.r_[np.zeros(3),np.full(len(cases),start)]
  history=[]
  for amp,dur in zip([*(40+sign*v),0.],[D,D,D,D,delay]):
   def rhs(t,y):
    m=moments(x,w,E@y[:3])
    return np.r_[-1e3*mode**2*y[:3]+co*amp*np.sin(pi*t/D)**2,
      [1.e9*velocity(W+1e-9*j,0.,m,p) for j,p in zip(y[3:],cases.values())]]
   sol=solve_ivp(rhs,(0,dur),state,t_eval=np.linspace(0,dur,int(round(dur*1e6))+1),max_step=step*1e-6,rtol=3e-12,atol=1e-14,method=method)
   assert sol.success
   state=sol.y[:,-1];history.extend(sol.y[:,1:].T)
  yy.append(np.array(history));mm.append(moments(x,w,E@state[:3]))
 Z=yy[0]-yy[1];m=np.subtract(*mm)
 assert abs(m[0])<2e-15 and abs(Z[-1,:3].sum())<2e-15
 for i,tag in enumerate(cases):
  trace=Z[:,i+3]
  if series is not None:series[tag]=trace
  yield dict(method=method,step_us=step,ng=ng,case=tag,peak_sample_nm=max(abs(trace)),end_nm=trace[-1],at_max_us=np.argmax(abs(trace))+1,dmean=m[0],dN=m[1],dH=m[2])
def evolution(width,amp,kind,n):
 chi=.1 if width==U else W**2/(pi*pi*.001)
 lam=chi*pi**2/width**2
 if kind=='FV':
  x=(np.arange(n)+.5)/n; w=np.full(n,1/n)
  def heat(y):
   return 4*chi*n*n/width**2*np.diff(np.r_[0.,np.diff(y),-2*y[-1]])
  def values(y):return y
  def proj(v):return v
 else:
  x,w=gauss(n*4)
  mat=np.cos(np.outer(x,np.arange(1,2*n,2))*pi/2)
  decay=-lam*np.arange(1,2*n,2)**2
  projmat=mat.T*(2*w)
  def heat(y):return decay*y
  def values(y):return mat@y
  def proj(v):return projmat@v
 b=width/(d*np.sqrt(pi))*np.exp(-(width*x/(2*d))**2)
 ts=np.array([.001,.002,.01,.02,.04,.1,.2,1.,10.,100.,1000.])*1e-6
 outs=[]
 for sign in [1,-1]:
  modes=amp*(np.array([1.,0,0])+sign*.001*np.array([2.,3,-5]))
  ini=np.cos(np.outer(x,[1,3,5])*pi/2)@modes if kind=='FV' else np.pad(modes,(0,n-3))
  def rhs(t,y):
   T=values(y[:n]);src=b*F(T);A=w@src;j,J=y[n:n+2]
   m=moments(x,w,T)
   return np.r_[heat(y[:n])+q/width*proj(src),ns*(A/B-j),nf*(j-J),
       [1e9*velocity(width+v*1e-9,J,m,p) for p,v in zip(cases.values(),y[n+2:])]]
  sol=solve_ivp(rhs,(0,ts[-1]),np.r_[ini,np.zeros(2+len(cases))],method='Radau' if kind=='FV' else 'BDF',
     rtol=2e-11,atol=np.r_[np.full(n,1e-14),1e-14,1e-14,np.full(len(cases),1e-17)],t_eval=ts,first_step=1e-13,max_step=5e-6)
  assert sol.success
  outs.append(sol.y[n+2:,:])
 for i,tag in enumerate(cases):
  for t,v in zip(ts,np.subtract(*outs)[i]):
   yield dict(W_m=width,a=amp,kind=kind,n=n,case=tag,t_us=t*1e6,gap_nm=v)
if __name__=='__main__':
 A=[*Atest('DOP853',5,48),*Atest('DOP853',1,96)]
 write('preparation',A)
 for l in A[-7:]:print(l['case'],l['peak_sample_nm'],l['end_nm'])
 E=[]
 for geom,amp in [(W,.05),(U,.009)]:
  for k,n in [('SP',48),('SP',96),('FV',128),('FV',256)]:
   print('run',geom,k,n,flush=True)
   E+=list(evolution(geom,amp,k,n))
 write('step',E)
 for l in E:
  if l['kind']=='SP' and l['n']==96 and l['t_us'] in [.01,1.,1000.]:
   print(l['W_m'],l['case'],l['t_us'],l['gap_nm'])

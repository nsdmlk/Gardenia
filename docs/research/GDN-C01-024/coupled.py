import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_banded
from scipy.integrate import cumulative_trapezoid
from pathlib import Path
import matplotlib.pyplot as plt
t,obs,_=np.loadtxt('../GDN-C01-020/inputs.csv',delimiter=',',skiprows=1).T
ip=110000.;B=1.44;R=.88;mu=4e-7*np.pi
def geom(ellipse=False):
 a,x,z=np.loadtxt('loops.csv',delimiter=',',skiprows=1).T
 scale=.5/np.ptp(x)
 X=R+(x-(x.max()+x.min())/2)*scale;Z=(287.4-z)*scale
 theta=np.arange(360)*np.pi/180
 c=np.cos(theta);s=np.sin(theta)
 r0=R if ellipse else X[a==9].mean()
 rr=[]
 for i in range(9,-1,-1):
  xx=X[a==i]-r0;zz=Z[a==i]
  rr.append(np.interp(theta,np.arctan2(zz,xx),np.hypot(xx,zz),period=2*np.pi))
 rr=np.array(rr)
 if ellipse:rr=np.linspace(.1,1,10)[:,None]*.25/np.hypot(c,s/1.32)
 g,w=np.polynomial.legendre.leggauss(32)
 flux=np.pi*np.mean(sum(W*(G+1)/2*rr**2/(r0+c*rr*(G+1)/2) for G,W in zip(g,w)),axis=1)
 A=flux[-1]
 spline=CubicSpline(np.r_[0,np.sqrt(flux/A)],np.vstack([np.zeros_like(c),rr]))
 def coeff(y):
  h=np.sqrt(y);r=spline(h);dr=spline(h,1)/(2*h[:,None])
  assert dr.min()>0
  radius=r0+c*r
  da=(np.roll(r,-1,1)-np.roll(r,1,1))/(2*np.pi/180)
  metric=(r*r+da*da)/(r*dr)
  avg=lambda q:2*np.pi*np.mean(q,axis=1)
  return avg(metric/radius),2*np.pi*avg(metric*radius),2*np.pi*avg(radius*r*dr)
 return A,coeff
def run(N,dt,chi,ellipse=False,ne=1.7e19,wide=False):
 A,coeff=geom(ellipse);h=1/N
 y=np.arange(1,N+1)*h;m=y-h/2
 M,H,_=coeff(y);V=coeff(m)[2]
 K=B*R*A*M/(2*np.pi*mu*ip)
 C=1.5*ne*1.602e-19
 ec=np.exp(-m/(.25 if wide else .1)**2);ec*=.96*40000/ip/ec.mean()
 u,l4,l6=np.loadtxt('../GDN-C01-022/power.csv',delimiter=',',skiprows=1).T
 power=np.interp(np.sqrt(m),u,l4+l6);power*=.96e6/np.mean(power*V)
 Te=50+450*(1-m)**1.5
 F=np.cumsum(Te**1.5);F/=F[-1]
 def tri(lo,hi,b):
  return solve_banded((1,1),np.array([np.r_[0,-hi[:-1]],1+lo+hi,np.r_[-lo[1:],0]]),b,check_finite=False)
 D=dt*M[:-1]/(mu*A*h*h)
 hi=dt*chi*H/V/h**2;hi[-1]*=2
 lo=dt*chi*np.r_[0,H[:-1]]/V/h**2
 out=[];balance=[]
 for step in range(1,round(.3975/dt)+1):
  eta=5.2e-5*1.5*17/Te**1.5
  rhs=F[:-1]-D*h*np.diff(eta*ec)
  rhs[-1]+=D[-1]*eta[-1]
  F[:-1]=tri(D*eta[:-1],D*eta[1:],rhs)
  E=ip/A*eta*(np.diff(np.r_[0,F])/h-ec)
  oh=2*np.pi*A*E**2/eta/V
  rhs=Te+dt*(power+oh)/C;rhs[-1]+=50*hi[-1]
  new=tri(lo,hi,rhs)
  balance.append(C*np.mean(V*(new-Te))/dt+2*C*chi*H[-1]*(new[-1]-50)/h-np.mean(V*(power+oh)))
  Te=new
  if step*dt<.1925-1e-8 or (step-round(.1925/dt))%round(.001/dt):continue
  q=K/F
  psi=cumulative_trapezoid(1/np.r_[q[0],q],np.r_[0,y],initial=0)
  q95=np.interp(.95*psi[-1],psi,np.r_[q[0],q])
  ix=np.where((q[:-1]<2)&(q[1:]>=2))[0]
  assert len(ix)==1
  i=ix[0];v=y[i]+h*(2-q[i])/(q[i+1]-q[i])
  out.append([np.sqrt(v),v*np.interp(v,y,np.gradient(q,h)),q95,q[0],2*np.pi*E[-1],Te[0],np.mean(oh*V),110*np.interp(.49**2,y,F)])
 assert len(out)==len(t) and max(abs(np.array(balance)))<.01
 return np.array(out).T
results={}
for name,args in dict(LIUQE=(3,),ellipse=(3,True),low=(1.5,),high=(6,),wide=(3,False,1.7e19,True),dense=(3,False,2e19),fast=(10,),veryfast=(15,)).items():
 v=run(160,.00025,*args);results[name]=v
 print(name,np.round(v[[0,1,2,3,5]][:,[0,-1]].T,4),flush=True)
np.savez('equilibria.npz',t=t,obs=obs,**results)
for N,dt in [(320,.00025),(160,.000125),(320,.000125)]:
 v=run(N,dt,3)
 print(N,dt,np.max(abs(v-results['LIUQE']),axis=1))
A,coeff=geom()
for x in [obs[0],obs[-1]]:
 print('required kA',B*R*A*coeff(np.array([x*x]))[0]/(4*np.pi*mu*1000))

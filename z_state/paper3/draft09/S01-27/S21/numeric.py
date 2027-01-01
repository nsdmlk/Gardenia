"""Independent moving-domain finite-volume and nodal integrations."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre
from functools import lru_cache
import csv
pi=np.pi;r=1.9/np.sqrt(6);d=.01904;chi=.1;q=4.365363490834583
coef=r*r/1021.7582426484306
def f(w):
 return coef*(-3/r-w/(2.44*1.9**2)+.5*np.sqrt(r/6.2)*(w/(w*w+(.01*r)**2)+w/(w*w+28*(.02*r)**2)-(.015*r)**2/w**3))
def k(w):
 z=w/d
 return coef*16/pi*4*pi*1e-7*pi**1.5*d*110200/(r*5.51/9.3)*(.07*z*z+(.34-.07*z*z)*.3*z)/w**2
U=brentq(f,.016,.017,xtol=1e-17)
F=lambda x:-np.expm1(-np.exp(8*x))
@lru_cache(None)
def mesh(n,method):
 a=pi*(np.arange(n)+.5)
 if method=='FV':return (np.arange(n)+.5)/n,np.ones(n)/n,a,None,None
 x=np.arange(n)/n;wt=np.ones(n)/n;wt[0]/=2
 return x,wt,a,None,None
def trial(n,method,gap,length,off,hot,p,delta=0,D=chi,second=1):
 w0=U+off*1e-9
 x,b,a,V,Vx=mesh(n,method)
 # hot: exact 10 us heat evolution of tent before switch-on
 init=1.799*w0/a**2*np.exp(-4*.1*a*a*1e-5/w0**2) if hot else .00002*(np.arange(n)==0)
 fv=method=='FV'
 init=np.cos(np.outer(x,a))@init
 if fv:init*=w0
 core,ratio,th=D
 coeff=core*np.where((np.arange(n)+.5)/n<1-th,1,ratio)
 face=np.r_[0,2/(1/coeff[1:]+1/coeff[:-1]),coeff[-1]]
 z=np.r_[init,0.,0.,off,0.]
 for stage,(dt,power) in enumerate([(10,p),(gap,0),(length,p*second),(2000,0)]):
  if dt==0:continue
  def rhs(t,y):
   j,l,o,m=y[-4:]; w=U+o*1e-9
   speed=f(w)-k(w)*np.exp(-(delta/d)**2)*l
   if stage==3:return np.array([-15200*j,88400*(j-l),speed*1e9,0.])
   v=y[:-4];temp=v/w if fv else v
   source=.5*(np.exp(-((w*x/2+delta)/d)**2)+np.exp(-((w*x/2-delta)/d)**2))*F(temp)/(d*np.sqrt(pi))
   absor=w*(source@b)
   if not fv:absor+=w*F(0)*np.exp(-(w/2/d)**2)/(2*n*d*np.sqrt(pi))
   if fv:
    # d(wT)/dt = d_x(4 chi T_x/w + x w' T)+ w source
    flux=4*face/w*n*np.r_[0,np.diff(temp),-2*temp[-1]]
    flux[1:-1]+=speed*np.arange(1,n)/n*(temp[:-1]+temp[1:])/2
    dr=n*np.diff(flux)+w*power*q*source
   else:
    dx=n*np.diff(np.r_[v,0])
    dr=4*n/w**2*np.diff(np.r_[0,coeff*dx]);dr[0]*=2
    dr+=power*q*source+x*speed/w*(dx+np.r_[0,dx[:-1]])/2
   return np.r_[dr,15200*(power*absor/F(0)-j),88400*(j-l),speed*1e9,absor*1e7 if stage==0 else 0.]
  sol=solve_ivp(rhs,(0,dt*1e-6),z if stage!=3 else z[-4:],method='BDF' if fv else 'Radau',rtol=2e-9,atol=np.r_[np.full(0 if stage==3 else n,2e-13),1e-12,1e-12,1e-7,1e-10])
  assert sol.success,(stage,sol.message)
  z=sol.y[:,-1]
 return z[-2],z[-1]
def root(n,method,gap,length,hot,p,delta=0,D=chi,second=1):
 x=(10+length*second)*42
 for _ in range(6):
  res,s=trial(n,method,gap,length,x,hot,p,delta,D,second)
  if abs(res)<.00002: return x,s
  x-=res
 raise ValueError(res)

with open('checks.csv','w') as out:
 writer=csv.writer(out)
 writer.writerow('method N core ratio thickness main_us cold_nm hot_nm length_nm cold_pp hot_pp'.split())
 for C in [(.1,.25,.25),(.1,.1,.25),(.1,.5,.125),(.1,1,.25),(.4,.25,.25),(.4,1,.25)]:
  for t in [85,120,160,200,260,320,400]:
   for m,n in ([('FV',64),('FD',64),('FD',128),('FV',128),('FV',256)] if t in (120,200) and C[1]<=.25 else [('FV',64)]):
    c,a=root(n,m,10,t,False,1.9998,D=C)
    h,b=root(n,m,10,t,True,1.9602,D=C)
    writer.writerow([m,n,*C,t,c,h,h-c,a,b]);out.flush()

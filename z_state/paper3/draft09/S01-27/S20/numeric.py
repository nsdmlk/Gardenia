"""Independent moving-domain finite-volume and cosine-Galerkin integrations."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre
from functools import lru_cache
import csv
pi=np.pi;r=1.9/np.sqrt(6);d=.01904;chi=.1;q=4.365363490834583
h=r*r/1021.7582426484306
def f(w):
 return h*(-3/r-w/(2.44*1.9**2)+.5*np.sqrt(r/6.2)*(w/(w*w+(.01*r)**2)+w/(w*w+28*(.02*r)**2)-(.015*r)**2/w**3))
def k(w):
 z=w/d
 return h*16/pi*4*pi*1e-7*pi**1.5*d*110200/(r*5.51/9.3)*(.07*z*z+(.34-.07*z*z)*.3*z)/w**2
U=brentq(f,.016,.017,xtol=1e-17)
F=lambda x:-np.expm1(-np.exp(8*x))
@lru_cache(None)
def mesh(n,method):
 a=pi*(np.arange(n)+.5)
 if method=='FV':return (np.arange(n)+.5)/n,np.ones(n)/n,a,None,None
 x,wt=roots_legendre(4*n);x=(x+1)/2
 return x,wt/2,a,np.cos(np.outer(x,a)),-a*np.sin(np.outer(x,a))
def trial(n,method,gap,length,off,hot,p,delta=0,D=chi,second=1):
 w0=U+off*1e-9
 x,b,a,V,Vx=mesh(n,method)
 # hot: exact 10 us heat evolution of tent before switch-on
 init=1.799*w0/a**2*np.exp(-4*D*a*a*1e-5/w0**2) if hot else .00002*(np.arange(n)==0)
 fv=method=='FV'
 if fv:
  init=w0*np.cos(np.outer(x,a))@init
 z=np.r_[init,0.,0.,off,0.]
 for stage,(dt,power) in enumerate([(10,p),(gap,0),(length,p*second),(2000,0)]):
  if dt==0:continue
  def rhs(t,y):
   j,l,o,m=y[-4:]; w=U+o*1e-9
   speed=f(w)-k(w)*np.exp(-(delta/d)**2)*l
   if stage==3:return np.array([-15200*j,88400*(j-l),speed*1e9,0.])
   v=y[:-4];temp=v/w if fv else V@v
   source=.5*(np.exp(-((w*x/2+delta)/d)**2)+np.exp(-((w*x/2-delta)/d)**2))*F(temp)/(d*np.sqrt(pi))
   absor=w*(source@b)
   if fv:
    # d(wT)/dt = d_x(4 chi T_x/w + x w' T)+ w source
    flux=4*D/w*n*np.r_[0,np.diff(temp),-2*temp[-1]]
    flux[1:-1]+=speed*np.arange(1,n)/n*(temp[:-1]+temp[1:])/2
    dr=n*np.diff(flux)+w*power*q*source
   else:
    dr=-4*D*(a/w)**2*v+2*V.T@(b*(power*q*source+x*speed/w*(Vx@v)))
   return np.r_[dr,15200*(power*absor/F(0)-j),88400*(j-l),speed*1e9,absor*1e7 if stage==0 else 0.]
  sol=solve_ivp(rhs,(0,dt*1e-6),z if stage!=3 else z[-4:],method='BDF' if fv else 'Radau',rtol=2e-9,atol=2e-15)
  assert sol.success
  z=sol.y[:,-1]
 return z[-2],z[-1]
def root(n,method,gap,length,hot,p,delta=0,D=chi,second=1):
 x=(10+length*second)*42
 for _ in range(6):
  res,s=trial(n,method,gap,length,x,hot,p,delta,D,second)
  if abs(res)<.00002: return x,s
  x-=res
 raise ValueError(res)
def run():
 with open('numeric.csv','w') as out:
  writer=csv.writer(out)
  writer.writerow('method N gap_us main_us ratio offset_mm chi err cold_nm hot_nm length_nm cold_pp hot_pp'.split())
  def compare(method,n,g,t,ratio=1,delta=0,D=.1,err=.01):
   c,c0=root(n,method,g,t,False,1.98*(1+err),delta/1000,D,ratio)
   h,h0=root(n,method,g,t,True,1.98*(1-err),delta/1000,D,ratio)
   row=[method,n,g,t,ratio,delta,D,err,c,h,h-c,c0,h0]
   writer.writerow(row);out.flush();print(*row)
   return np.array(row[8:])
  for g,t,ratio in [(0,95,1),(0,130,1),(10,85,1),(990,3,1),(990,100,.01)]:
   a=[compare(m,n,g,t,ratio) for m,n in [('SP',32),('SP',64),('FV',64),('FV',128),('FV',256)]]
   assert max(abs(a[1]-a[-1]))<.01
  for g in [0,10]:
   for t in [45,65,80,90,100,110,120,130,140,150,170,200]:compare('SP',32,g,t)
  for D in [.08,.1,.12,.4]:
   for delta in [0,.5,1,2,5]:compare('SP',32,10,85,1,delta,D)
  for err in [.0,.015,.02,.05]:compare('SP',32,10,85,err=err)
if __name__=='__main__':run()

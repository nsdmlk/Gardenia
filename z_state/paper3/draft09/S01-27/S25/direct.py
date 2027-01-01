"""Direct response stress test for S24-A only. xi is not calibrated."""
import numpy as np,csv
from prep import Aweights,D,delay,t0,f,solve_ivp
a,v,r=Aweights()
freq=np.array([1,3,5]); coeff=np.array([10,5,1])/16
mean=2*np.array([1,-1,1])/(freq*np.pi)
W=.1247
def solve(sign,xi,h):
 start=solve_ivp(lambda t,x:[f(W+x[0]*1e-9)*1e9],(0,-t0),[0.],rtol=2e-12,atol=1e-10).y[0,-1]
 y=[0,0,0,start];series=[]
 for amp,length in zip(list((40+sign*v)[::-1])+[0],[D]*4+[delay]):
  def rhs(t,z):
   m=z[:3]
   return np.r_[-1e3*freq**2*m+amp*coeff*np.sin(np.pi*t/D)**2,1e9*(f(W+z[3]*1e-9)-xi*(m@mean))]
  s=solve_ivp(rhs,(0,length),y,method='DOP853',rtol=1e-11,atol=[1e-15]*3+[1e-11],max_step=h,t_eval=np.linspace(0,length,1+int(round(length*1e6))))
  assert s.success
  y=s.y[:,-1];series.extend(s.y[:,1:].T)
 return np.array(series)
with open('direct.csv','w') as out:
 w=csv.writer(out);w.writerow('xi step_us max_dmean max_dW_nm dW0_nm shiftMinus_nm shiftPlus_nm'.split())
 for xi in [0,1e-4,.001,.01]:
  for step in [5,1]:
   a,b=[solve(s,xi,step*1e-6) for s in (-1,1)]
   z=b-a
   assert abs(z[-1,:3]@mean)<1e-12
   w.writerow([xi,step,abs(z[:,:3]@mean).max(),abs(z[:,3]).max(),z[-1,3],a[-1,3],b[-1,3]])


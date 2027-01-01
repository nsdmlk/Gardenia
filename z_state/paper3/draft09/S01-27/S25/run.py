"""S25. SI units unless a named field specifies otherwise. Execute from this directory."""
import numpy as np,csv,sys
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from multiprocessing import Pool
from sim import U,coef,f,r,q,d
with open('initial.csv') as stream:I={(int(z['off']),int(z['sign'])):z for z in csv.DictReader(stream)}
B=1-np.exp(-1.)
offsets=[3,30,100,500,1000,2000]
cases={'base':{},'chi_low':dict(c=.05),'chi_high':dict(c=.2),'d16':dict(d0=.016),'d30':dict(d0=.03),'miss5':dict(aim=.005),'fast':dict(tau=.5),'slow':dict(tau=2),'p99':dict(power=.99),'p101':dict(power=1.01)}
for a in [-.01,-.001,.001,.01]:cases['mre'+str(a)]=dict(eta=a)
def prog(name):
 if name=='p':return [(10,1,1),(10,0,0),(120,1,1)]
 if name=='a':return [(100,0,1),(30,1,1),(100,1,0)]
 if name=='box':return [(50000,1,1)]
 if name=='ramp':return [(100,0,1),(49900,1,1),(100,1,0)]
 if name=='hold':return [(1e6,1,1)]
 if name=='rise':return [(100,0,1),(999900,1,1)]
 raise ValueError(name)
def case(off,profile,side,name,n,fv,c=.1,d0=d,aim=0,tau=1,power=1,eta=0,tight=False):
 # Full width on computational mesh, physical radius X/2
 W0=U+off*1e-6
 def free(w):return f(w)-eta*coef*3/r
 ur=brentq(free,.015,.019,xtol=1e-17)
 scale=coef*16/np.pi*4*np.pi*1e-7*np.pi**1.5*d0*110200/(r*5.51/9.3)*np.exp(-(aim/d0)**2)
 def K(w):
  z=w/d0
  return scale*(.102*z+.07*z*z-.021*z**3)/w**2
 moving=name in ['hold','rise']
 m=n*3//4; grid0=np.arange(n+1)
 v=grid0/n if moving else np.minimum(grid0/m,1)
 add=0 if moving else U/4*(np.maximum(0,grid0-m)/(n-m)-v)
 chi=c*np.where(grid0[:-1]<m,1,.25)
 def mesh(w):return w*v+add
 X=mesh(W0); x=((X[1:]+X[:-1])/2 if fv else X[:-1])/W0
 if profile=='S22':
  k=np.pi*(np.arange(48)+.5)
  initial=np.cos(np.outer(x,k))@(1.799*W0/k**2*np.exp(-4*.1*k*k*1e-5/W0**2)) if side=='H' else .00002*np.cos(np.pi*x/2)
  j=l=0
 else:
  # Slower-cooling branch '-' has the HIGHER temperature (S24 sign reversed).
  row=I[off,-1 if side=='H' else 1]
  initial=np.cos(np.outer(x,np.pi*(np.arange(80)+.5)))@np.array([float(row['m'+str(i)]) for i in range(80)])
  j,l=[.5*sum(float(I[off,s][key]) for s in (-1,1)) for key in ['j','J']]
 y=np.r_[initial*np.diff(X)*n/U if fv else initial,j,l,off*1e-6,0.]
 ns=15200/tau; nf=88400/tau
 total=incident=0.; maxt=initial.max()
 def fun(t,y):
  j,l,o,e=y[-4:];w=U+o
  speed=free(w)-K(w)*l
  p=1.98*power*(p0+(p1-p0)*t/dt)
  X=mesh(w);dx=np.diff(X)
  if fv:
   T=y[:-4]*U/n/dx
   rr=(X[:-1]+X[1:])/4
  else:
   T=np.r_[y[:-4],0.]
   rr=X/2
  b=(np.exp(-((rr+aim)/d0)**2)+np.exp(-((rr-aim)/d0)**2))/(2*d0*np.sqrt(np.pi))
  src=b*(-np.expm1(-np.exp(8*T)))
  if fv:
   A=src@dx
   res=dx/chi
   flux=8*np.r_[0,np.diff(T)/(res[:-1]+res[1:]),-T[-1]/res[-1]]
   flux[1:-1]+=speed*v[1:-1]*(T[1:]+T[:-1])/2
   dr=(np.diff(flux)+p*q*src*dx)*n/U
  else:
   A=(src[1:]+src[:-1])@dx/2
   slope=np.diff(T)/dx
   dr=8*np.diff(np.r_[0,chi*slope])/(dx+np.r_[0,dx[:-1]])
   dr+=p*q*src[:-1]+speed*v[:-1]*(slope+np.r_[0,slope[:-1]])/2
  return np.r_[dr,ns*(p*A/B-j),nf*(j-l),speed,p*A]
 def stop(t,y):return U+y[-2]-.001
 stop.terminal=True
 for length,p0,p1 in prog(name):
  dt=length*1e-6
  sol=solve_ivp(fun,(0,dt),y,rtol=2e-11 if tight else 4e-10,atol=np.r_[np.full(n,1.e-13),1e-13,1e-13,1e-15,1e-14]*(.1 if tight else 1),method='BDF' if fv else 'Radau',events=stop if moving else None,max_step=.0001 if tight else .003)
  assert sol.success,sol.message
  t=sol.t[-1]; total+=t; incident+=1.98*power*t*(p0+(p1-p0)*.5*t/dt)
  W=U+sol.y[-2]
  if not moving:assert np.min(W)>U/4
  assert np.max(W)<2*d0
  maxt=max(maxt,(sol.y[:-4]*U/n/np.diff(mesh(W[:,None]),axis=1).T if fv else sol.y[:-4]).max())
  y=sol.y[:,-1]
  if sol.status==1:break
 absorbed=y[-1]
 if moving:
  outcome='hit' if sol.status==1 else 'limit'
  time=total if outcome=='hit' else None
  end=None
 else:
  # Analytic filter ring-down. 3 ms for nominal, 6 ms when times double.
  j,l,o,_=y[-4:]
  def tail(t,x):
   w=U+x[0]
   drive=l*np.exp(-nf*t)+j*nf/(nf-ns)*(np.exp(-ns*t)-np.exp(-nf*t))
   return [free(w)-K(w)*drive]
  length=.003*max(1,tau)
  sol=solve_ivp(tail,(0,length),[o],rtol=1e-12,atol=5e-17,method='DOP853')
  assert sol.success
  end=U+sol.y[0,-1]
  assert .001<end<.03 and abs(end-ur)>1e-11
  if end>ur:
   assert free(end)>0
   outcome='growth';time=None
  else:
   time=total+length+quad(lambda w:-1/free(w),.001,end,epsabs=1e-11,epsrel=2e-11)[0]
   outcome='hit' if time<=60 else 'late'
 assert absorbed<=incident
 return [ur*1e3,(end-ur)*1e6 if end else None,outcome,time,incident,absorbed,maxt]
def calculate(task):
 off,profile,name,tag,n,method=task
 rows=[case(off,profile,side,name,n,method!='FD',tight=method=='tight',**cases[tag]) for side in ['C','H']]
 a,b=rows
 delta=(a[3]-b[3]) if a[3] and b[3] else None
 return [*task,a[0],*a[1:],*b[1:],delta,100*delta/a[3] if delta!=None else None,a[4]-b[4],a[5]-b[5]]
def jobs():
 for pair in ['S22','B']:
  for name in ['p','a','box','ramp','hold','rise']:
   for off in offsets:yield off,pair,name,'base',64,'FV'
 for tag in list(cases)[1:]:
  for off,name in [(3,'a'),(500,'ramp')]:yield off,'S22',name,tag,64,'FV'
 for pair in ['S22','B']:
  for off,name in [(3,'p'),(500,'ramp'),(2000,'box'),(500,'rise')]:
   for n,solver in [(128,'FV'),(96,'FD'),(64,'tight')]:yield off,pair,name,'base',n,solver
if __name__=='__main__':
 work=list(jobs())
 with open('results.csv','w') as out, Pool(int(sys.argv[1]) if len(sys.argv)>1 else 4) as pool:
  wr=csv.writer(out)
  wr.writerow('off_um pair name tag N method root_mm remC_um C tc_s incC_s absC_s maxC remH_um H th_s incH_s absH_s maxH diff_s pct incDiff_s absDiff_s'.split())
  for row in pool.imap(calculate,work):wr.writerow(row);out.flush()


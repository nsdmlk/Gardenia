"""Two preparations in SI. ms only in output labels. See the report for assumptions."""
import numpy as np, csv
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import root,brentq
from scipy.special import roots_legendre
from scipy.linalg import eigh_tridiagonal
from math import pi
from sim import f,k,U,d,q
D=.00025; delay=1e-5; t0=4*D+delay; ns,nf=15200.,88400.
B=1-np.exp(-1.)
F=lambda x:-np.expm1(-np.exp(8*x))
def law(w):
 if w<2*d:return f(w),k(w)
 a=w/d
 return f(w),k(w)*(.07*a*a+(.34-.07*a*a)*np.exp(-1/a))/(.102*a+.07*a*a-.021*a**3)
def hco(alpha):return np.poly([np.exp(-ns*D),np.exp(-nf*D),alpha])[::-1]
def levels(alpha,eps,sign):return (eps*(1+sign*.5*hco(alpha)))[::-1]
def solve_w(param,eps,sign):
 alpha,x=param
 z=[0,0,x]
 out=[]
 for dt,v in zip([D]*4+[delay],list(levels(alpha,eps,sign))+[0]):
  def rhs(t,y):
   j,l,w=y
   return ns*(v*np.sin(pi*t/D)**2-j),nf*(j-l),1e9*(f(U+w*1e-9)-k(U+w*1e-9)*l)
  sol=solve_ivp(rhs,[0,dt],z,method='DOP853',rtol=2e-12,atol=[1e-15,1e-15,1e-11],max_step=D/32,t_eval=np.linspace(0,dt,251 if dt==D else 11))
  assert sol.success
  z=sol.y[:,-1];out.extend(sol.y[:,1:].T)
 return np.array(out)
def shoot(eps):
 def error(param):
  return [solve_w(param,eps,s)[-1,2]/eps for s in [-1,1]]
 x=root(error,[1.,eps*22390],tol=1e-10)
 assert max(abs(np.array(error(x.x))))<1e-6
 return x.x
def shapes(W,chi,n,cell):
 K=pi*(np.arange(n)+.5)
 if not cell:
  x,w=roots_legendre(4*n);x=(x+1)/2;w=w/2
  mat=np.cos(np.outer(x,K)); proj=2*mat.T*w
  lam=4*chi*(K/W)**2
 else:
  x=(np.arange(n)+.5)/n;w=np.full(n,1/n)
  mat=np.cos(np.outer(x,K));proj=2*mat.T*w
  lam=16*chi*(n*np.sin(K/(2*n))/W)**2
 b=W/(d*np.sqrt(pi))*np.exp(-(W*x/(2*d))**2)
 return mat,proj,lam,b,w
def Aweights():
 r=1000*np.array([1.,9.,25.]);omega=2*pi/D
 factors=np.array([10,5,1])/16*np.exp(-r*delay)*(-np.expm1(-r*D))*omega**2/(2*r*(r*r+omega**2))
 T=factors[:,None]*np.exp(-np.outer(r,D*np.arange(4)))
 v=np.linalg.solve(np.vstack([np.ones(4),T]),[0,2,3,-5])
 r0=36/np.max(abs(v))
 return T,v*r0,r0
def run(stage,eps,n,cell,sign,param,dtus=1,cmd=None,fault=0):
 pure=stage=='A'
 W=.1247 if pure else U
 chi=W**2/(pi*pi*.001) if pure else .1
 mat,proj,lam,b,w=shapes(W,chi,n,cell)
 G=lambda y:float(w@(b*F(mat@y)))
 if pure:
  T,v,r0=Aweights()
  lev=(40+sign*v)[::-1]; offset=solve_ivp(lambda t,y:[1e9*f(W+y[0]*1e-9)],(0,-t0),[0.],rtol=1e-12,atol=1e-11).y[0,-1]
  heat=np.r_[np.array([10,5,1])/16,np.zeros(n-3)]
  if cell:heat=proj@(mat[:,0]**5)
 else:
  lev=levels(param[0],eps,sign);offset=param[1]
 z=np.r_[np.zeros(n+2),offset]
 traces=[];commands=[]
 for stage_i,(L,val) in enumerate(zip([D]*4+[delay,.001],[*lev,0.,1.])):
  prep=stage_i<4
  def control(t,y,A):
   if not prep:return val
   if cmd is None:return val*np.sin(pi*t/D)**2*(1 if pure else B/A)
   return max(0.,float(cmd[stage_i](t)))*(1+fault*(stage_i==0))
  def rhs(t,y):
   j,l,x=y[-3:];temp=y[:-3]
   dep=b*F(mat@temp);A=w@dep
   p=control(t,y,A)
   if pure and prep:src=p*heat;ua=0
   else:src=p*q/W*(proj@dep);ua=p*A/B
   free,K=law(W+1e-9*x)
   return np.r_[-lam*temp+src,ns*(ua-j),nf*(j-l),1e9*(free-K*l)]
  if pure and stage_i==5:z[-1]=0 # exact free target at switch
  ts=np.linspace(0,L,1+round(L*1e6/dtus))
  sol=solve_ivp(rhs,(0,L),z,t_eval=ts,method='Radau' if cell else 'BDF',rtol=2e-10,atol=np.r_[np.full(n,1e-14),1e-14,1e-14,1e-9],max_step=5e-6)
  assert sol.success
  z=sol.y[:,-1]
  arr=sol.y.T;temps=arr[:,:n]@mat.T
  a=F(temps)@(b*w)
  pp=np.array([control(t,r,s) for t,r,s in zip(ts,arr,a)])
  if prep:commands.append(CubicSpline(ts,pp,bc_type='clamped'))
  if stage_i==4:
   sw=np.r_[z[-3:],a[-1],z[:n].sum(),temps[-1]@w]
   modes=z[:n].copy()
  traces.extend(np.column_stack([pp,arr[:,-3:],a,arr[:,:n].sum(1),temps.min(1),temps.max(1)])[1:])
 return sw,np.array(traces),commands,modes
def go():
 print('U',U,'A weights',Aweights()[1:])
 for eps in [.001,.05]:
  par=shoot(eps)
  print('shoot',eps,par)
  v0,v1=[solve_w(par,eps,s) for s in [-1,1]]
  print('filter, width history maxima',np.max(abs(v1-v0),0),'end',v1[-1]-v0[-1])
  np.savetxt('target_'+str(eps)+'.csv',np.column_stack([np.arange(1,len(v1)+1),v0,v1]),delimiter=',',header='us,jminus,Jminus,Wminus_nm,jplus,Jplus,Wplus_nm',comments='')
 with open('tests.csv','w') as f0:
  out=csv.writer(f0);out.writerow('stage eps method n dtus fault alpha initial_nm pmax max_theta peak_minus peak_plus mean_minus mean_plus dA0 dj0 dJ0 dw0_nm max_dj max_dJ max_dw_nm dW01_nm dW1_nm dJ1'.split())
  for stage,eps in [('A',0),('B',.001),('B',.05)]:
   param=shoot(eps) if eps else [0,0]
   commands={}
   for name,n,us,fault in [('G',32,1,0),('G',80,1,0),('G',80,.5,0),('FD',96,1,0),('FD',192,.5,0),('FD',192,.5,.001)]:
    if not eps and fault:continue
    runs=[run(stage,eps,n,name=='FD',s,param,us,commands.get((us,s)) if name=='FD' else None,fault if s==1 else 0) for s in [-1,1]]
    if name=='G':
     for s,z in zip([-1,1],runs):commands[us,s]=z[2]
    (a,x,_,c),(b,y,_,e)=runs
    l=int(1010/us); diff=y-x
    if not eps:
     assert abs(a[2])+abs(b[2])<1.e-4
     if name=='G':print('mode error',np.max(abs(e[:3]-c[:3]-2*Aweights()[2]*np.array([2,3,-5]))))
    row=[stage,eps,name,n,us,fault,*param,max(x[:l,0].max(),y[:l,0].max()),max(x[:l,7].max(),y[:l,7].max()),a[4],b[4],a[5],b[5],b[3]-a[3],*(b-a)[:3],*np.max(abs(diff[:l,1:4]),0),diff[l+int(100/us)-1,3],diff[-1,3],diff[-1,2]]
    out.writerow(row);f0.flush()
    if name=='G' and us==.5:
     np.savetxt('path_'+str(eps)+'.csv',np.column_stack([(np.arange(1,len(x)+1)*us-1010),x[:,:6],y[:,:6]]),delimiter=',',header='time_us,uMinus,jMinus,JMinus,Wminus_nm,Aminus,peakMinus,uPlus,jPlus,JPlus,Wplus_nm,Aplus,peakPlus',comments='')
     print('main',row)
if __name__=='__main__':go()


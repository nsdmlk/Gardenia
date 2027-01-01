"""S29. Based on the S25 moving grid. SI units unless a named field specifies otherwise. Execute from this directory."""
import numpy as np,csv,sys
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from multiprocessing import Pool
from sim import U,coef,f,r,q,d
with open('initial.csv') as stream:I={(int(z['off']),int(z['sign'])):z for z in csv.DictReader(stream)}
B=1-np.exp(-1.)

from sim import k as coupling
laws={'base':(0,0),'R':(1,0),'O':(0,.001/1.5),'RO':(1,.001/1.5)}
def trial(job):
 profile,side,model,method=job
 rho,zeta=laws[model]
 n=int(method[2:]);fv=method[:2]!='FD'
 off=2000;c=.1;W0=U+.002
 m=n*3//4; grid=np.arange(n+1)
 v=np.minimum(grid/m,1)
 add=U/4*(np.maximum(0,grid-m)/(n-m)-v)
 chi=c*np.where(grid[:-1]<m,1,.25)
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
 ns=15200.; nf=88400.
 def filters(t):
  es=np.exp(-ns*t);ef=np.exp(-nf*t)
  return j0*es,l0*ef+j0*nf/(nf-ns)*(es-ef)

 def fun(t,y):
  j,l,o,e=y[-4:];w=U+o

  if tail:j,l=filters(origin+t)
  p=1.98*(p0+(p1-p0)*t/dt)
  X=mesh(w);dx=np.diff(X)
  if fv:
   T=y[:n]*U/n/dx
   rr=(X[:-1]+X[1:])/4
  else:
   T=np.r_[y[:n],0.]
   rr=X/2
  b=np.exp(-(rr/d)**2)/(d*np.sqrt(np.pi))
  psi=np.expm1(1.5*np.log1p(T))
  M=(psi@dx if fv else (psi[1:]+psi[:-1])@dx/2)/w
  den=1+rho*M
  K=coupling(w);F=-f(w)
  speed=(-F-K*l-zeta*M)/den
  if components:return M,speed,float(np.max(T)),float(np.sqrt((T**2@dx if fv else (T[1:]**2+T[:-1]**2)@dx/2)/w))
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
  if tail:
   assert F>0
   return np.r_[dr,rho*M/den,-zeta*M/(F*den),-K*l/(F*den),0.,0.,speed,0.]
  return np.r_[dr,ns*(p*A/B-j),nf*(j-l),speed,p*A]

 components=tail=False
 item=dict(pair=profile,side=side,model=model,method=method)
 hist=[]; tstart=0.
 for phase,dt,p0,p1 in [('up',1e-4,0,1),('flat',.0499,1,1),('off',1e-4,1,0),('star',.003,0,0),('end',.030,0,0)]:
  if phase=='star':j0,l0=y[-4:-2];tail=True;y=np.r_[y[:n],0.,0.,0.,y[-4:]]
  origin=.003 if phase=="end" else 0.
  if tail:y[n:n+3]=0
  tol=np.r_[np.full(n,4e-14),([1e-17,1e-17,1e-17] if tail else []),1e-14,1e-14,1e-16,1e-15]
  tight=method.startswith("FT")
  sol=solve_ivp(fun,(0,dt),y,rtol=3e-12 if tight else 3e-11,atol=tol*(.1 if tight else 1.),method='BDF' if fv else 'Radau',dense_output=tail,max_step=.0001 if tight else .0003)
  assert sol.success
  assert min(U+sol.y[-2])>.012 and max(U+sol.y[-2])<2*d
  y=sol.y[:,-1].copy();tstart+=dt
  if tail:y[-4:-2]=filters(origin+dt)
  if phase in ('off','star','end'):
   components=True
   M,speed,peak,rms=fun(dt,y);components=False
   for key,z in dict(w=U+y[-2],M=M,v=speed,peak=peak,rms=rms,j=y[-4],J=y[-3]).items():item[phase+'_'+key]=z
   if tail:
    for key,z in zip('ROJ',y[n:n+3]):item[phase+'_D'+key]=z
    hist.append(sol.sol)
 assert abs(y[-1])<.1 and item['end_w']<U and item['end_w']>.012
 return item,hist
def flight(a,b):
 return quad(lambda w:-1/f(w),a,b,epsabs=3e-14,epsrel=1e-13)[0]
def compare(task):
 profile,model,mth=task
 (C,a),(H,b)=[trial((profile,side,model,mth)) for side in 'CH']
 k0=int(mth[2:])
 def gap(field):return C[field]-H[field]
 def base(p):return flight(H[p+'_w'],C[p+'_w'])
 def diff(p):return sum(gap(p+'_D'+z) for z in 'ROJ')
 # First common level below both at t_star (the smaller width at t_star)
 lo=min(C['star_w'],H['star_w'])
 def crossing(h,lo=lo):
  if U+h(0)[-2]<=lo:return 0.
  return brentq(lambda x:U+h(x)[-2]-lo,0,.03,xtol=1e-16)
 entry=[crossing(z[-1]) for z in [a,b]]
 arr=[z[-1](v)[k0:k0+3] for z,v in zip([a,b],entry)]
 early=sum(arr[0]-arr[1])
 final=base('end')
 out=dict(pair=profile,model=model,method=mth,free_off_us=1e6*base('off'),free_star_us=1e6*base('star'),
  late_gap_us=1e6*final,early_gap_us=1e6*(entry[0]-entry[1]),common_level_mm=1000*lo,
  tail_diff_ns=1e9*diff('end'),change_ns=1e9*(diff('end')-early),
  C12_s=.0831+flight(.012,C['end_w']),H12_s=.0831+flight(.012,H['end_w']),
  check_star_ps=1e12*(final-base('star')-diff('end')),check_off_ps=1e12*(base('star')-base('off')-diff('star')),
  check_event_ps=1e12*(entry[0]-entry[1]-base('star')-early))
 for phase in ('star','end'):
  for key in 'ROJ':out[phase+'_D'+key+'_ns']=gap(phase+'_D'+key)*1e9
 for key,z in zip('ROJ',arr[0]-arr[1]):out['move_'+key+'_ns']=1e9*(gap('end_D'+key)-z)
 print(profile,model,mth,round(lo*1000,4),*[round(out[k],6) for k in ('free_star_us','late_gap_us','tail_diff_ns','change_ns','check_star_ps','check_event_ps')],flush=True)
 points=[]
 for u in [0.,.01,.025,.05,.1,.15,.2,.3,.4,.5,.65,.8,1.,1.25,1.5,1.75,2.,2.5,3.,3.5,4.,4.5,5.]:
  level=lo-u*1e-6
  times=[crossing(z[-1],level) for z in [a,b]]
  vals=[z[-1](v)[k0:k0+3] for z,v in zip([a,b],times)]
  delta=1e9*(diff('end')-sum(vals[0]-vals[1]))
  err=1e12*(final-(times[0]-times[1])-delta*1e-9)
  assert abs(err)<.15
  points.append(dict(pair=profile,model=model,method=mth,depth_um=u,level_mm=1000*level,
     tC_ms=times[0]*1000,tH_ms=times[1]*1000,late_minus_local_ns=delta,check_ps=err))
 return C,H,out,points
def write(fn,rows):
 with open(fn+'.csv','w',newline='') as a:
  w=csv.DictWriter(a,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':
 jobs=[(p,m,s) for s in ['FV64','FV128','FD96','FT64'] for m in laws for p in ('B','S22')]
 with Pool(2) as pool:
  rows=list(pool.imap(compare,jobs))
 write('individual',[v for c,h,_,_ in rows for v in [c,h]])
 write('gaps',[g for c,h,g,_ in rows])

 write('depth',[v for c,h,g,pts in rows for v in pts])

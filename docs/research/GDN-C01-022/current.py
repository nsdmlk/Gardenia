# No island width input. Currents in kA, current density in kA/m2.
import numpy as np
from scipy.integrate import cumulative_trapezoid as integral
from pathlib import Path
import hashlib
t,r,b=np.loadtxt('../GDN-C01-020/inputs.csv',delimiter=',',skiprows=1).T
ip=110.;a=.25;kap=1.32
K=5*a*a*1.44/(.88*ip/1000)*(1+kap**2)/2
y=np.linspace(0,1,4001)
u=r*r
R,L4,L6=np.loadtxt('power.csv',delimiter=',',skiprows=1).T
names=[];data=[];profiles=[]
def case(name,bs=0,tau=.1,late=False,shape=0,eff=40,power=2,wide=False):
 ec=.96*eff*(1-np.exp(-(t-.4)/tau)) if tau else np.full_like(t,.96*eff)
 oh=ip-ec-bs
 j=np.interp(np.sqrt(y),R,L4+L6) if late else np.exp(-(16 if wide else 100)*y)
 E=integral(j,y,initial=0);j/=E[-1];E/=E[-1]
 # BS test shape, zero on axis
 B=lambda v:v*v*(3-2*v)
 k=lambda v:K*(1+shape*v**power)
 h=(ip*k(u)*u/2-ec*np.interp(u,y,E)-bs*B(u))/oh
 assert np.all((h>0)&(h<1))
 n=np.log1p(-h)/np.log1p(-u)
 assert min(n)>1
 def field(v):
  J=oh[:,None]*(1-(1-v)**n[:,None])+ec[:,None]*np.interp(v,y,E)+bs*B(v)
  return k(v)*v*ip/np.maximum(J,1e-20)
 jo=oh*n*(1-u)**(n-1);je=ec*np.interp(u,y,j);jb=bs*6*u*(1-u)
 s=2+2*power*shape*u**power/(1+shape*u**power)-4*(jo+je+jb)/(ip*k(u))
 q=field(y);q[:,0]=K*ip/(oh*n+ec*j[0])
 psi=integral(1/q,y,axis=1,initial=0)
 q95=np.array([np.interp(.95*p[-1],p,Q) for p,Q in zip(psi,q)])
 assert np.max(abs(np.diag(field(u[:,None]))-2))<1e-9
 assert np.min(np.diff(q,axis=1))>-1e-6
 if name is None:return q95
 print(name,'s, q95, q0, n',[(float(round(min(v),3)),float(round(max(v),3))) for v in [s,q95,q[:,0],n]])
 names.append(name);data.append(s)
 area=np.pi*a*a*kap
 for i in [0,len(t)-1]:
  jj=np.array([oh[i]*n[i]*(1-y)**(n[i]-1),ec[i]*j,bs*6*y*(1-y)])
  assert abs(integral(jj.sum(0),y)[-1]-ip)<.002
  for m in range(0,len(y),10):profiles.append([len(names)-1,t[i],np.sqrt(y[m]),q[i,m],*(jj[:,m]/area)])
 return np.c_[t,ec,oh,n,s,q95,q[:,0],(jo+je+jb)/area]
out=case('base')
case('instant',tau=0)
case('BS10',bs=11)
case('BS20',bs=22)
case('latePower',late=True)
case('effLow',eff=30)
case('effHigh',eff=50)
case('edge20',shape=.2)
case('edge30',shape=.3)
case('broad',wide=True)
for pwr in [2,4]:
 lo=0.;hi=1.5
 for _ in range(13):
  mid=(lo+hi)/2
  if np.mean(case(None,shape=mid,power=pwr))<7:lo=mid
  else:hi=mid
 print('edge coefficient',mid)
 case('constraint'+str(pwr),shape=mid,power=pwr)
np.savetxt('base.csv',out,delimiter=',',header='t,EC_kA,OH_kA,n,s,q95,q0,j_res_kA_m2',comments='')
np.savetxt('profiles.csv',profiles,delimiter=',',header='index,t,rho,q,jOH,jEC,jBS',comments='',fmt='%.9g')
np.savetxt('shear.csv',np.column_stack([t,*data]),delimiter=',',header='t,'+','.join(names),comments='')
print(K,hashlib.sha256(Path('shear.csv').read_bytes()).hexdigest())

import numpy as np,json
from pathlib import Path
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
src=Path('../GDN-C01-019')
P=json.loads((src/'locked.json').read_text())
t,r,b=np.loadtxt('inputs.csv',delimiter=',',skiprows=1).T
T,W,old=np.loadtxt(src/'56171.csv',delimiter=',',skiprows=1).T
f,z,r0=P['f'],P['z'],P['r0']
def J(x):
 return (1-f)*(1-(1-x*x)**(P['nu']+1))+f*(1-np.exp(-100*x*x))
def shear(x):
 return 2-x*(J(x+1e-6)-J(x-1e-6))/2e-6/J(x)
def run(x,s,B,step=.0005):
 c=P['C']*B*np.sqrt(x)/s*(x*x/(1-x*x))**P['shape']/P['norm']
 def rhs(a,y):
  R=np.interp(a,t,x)
  u=y/(250*R)
  G=u/(u*u+.0001)+u/(u*u+.0112)-.000225/u**3
  return 250*R*(z-(z+1.4)*u/np.sqrt(u*u+((z+1.4)/5)**2)+np.interp(a,t,c)*G)/(P['tau']*(R/r0)**2)
 return solve_ivp(rhs,(T[0],T[-1]),[W[0]],t_eval=T,max_step=step,rtol=1e-9,atol=1e-10).y[0]
qeff=2*J(r)/r**2
for a in [r,b,shear(r),qeff,P['qa']*r*r/J(r)]:print(a.min(),a.max())
one=np.ones_like(t)
v={}
for name,x,s,B in [('original',one*r0,shear(r0),one),('beta',one*r0,shear(r0),b),('radius',r,shear(r0),one),('geometry',r,shear(r),one),('combined',r,shear(r),b),('static',one*r[0],shear(r[0]),one)]:
 y=run(x,s,B)
 assert len(y)==len(T)
 v[name]=y
 err=(y-W)[1:]
 print(name,np.round([np.mean(err**2)**.5,err.mean(),y[-1],np.max(abs(y-run(x,s,B,.00025)))],6))
np.testing.assert_allclose(v['original'],old,atol=1e-6)
np.savetxt('results.csv',np.column_stack([T,W,*v.values()]),delimiter=',',header='t_s,W_mm,'+','.join(v),comments='')
fig,(ax,ay)=plt.subplots(2,1,figsize=(8,6),sharex=True,layout='constrained')
ax.plot(t,r,label='ASTRA q=2 (Fig. 11b)')
ax.axhline(r0,ls='--',label='GDN-019',color='gray')
ax.set_ylabel('Normalized radius');ax.legend()
ay.plot(T,W,'k.',label='TCV 56171')
for key in ['original','geometry','combined','static']:ay.plot(T,v[key],label=key,ls='--' if key=='static' else '-')
ay.legend(ncol=3);ay.set(xlabel='t, s',ylabel='W, mm')
fig.savefig('check.png',dpi=150)
# Independent consistency test at the original qa and nu
A=1-(1-r*r)**(P['nu']+1)
D=1-np.exp(-100*r*r)
finv=(P['qa']*r*r/2-A)/(D-A)
print('f required',finv.min(),finv.max())
np.savetxt('geometry.csv',np.c_[t,r,shear(r),qeff,P['qa']*r*r/J(r),finv],delimiter=',',header='t_s,rho2,s_proxy,qa_eff,q_original_at_rho2,f_required',comments='')

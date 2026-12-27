import numpy as np,csv
from scipy.integrate import solve_ivp
from scipy.sparse import diags
from scipy.special import erf
D=.1247**2/(np.pi**2*.001);d=.01904;w=.1247;q=4.365363490834535
rows=[]
def solve(n,gain,method):
 dx=w/(2*n);r=dx*np.arange(n)
 p=gain*np.exp(-(r/d)**2)/(np.sqrt(np.pi)*d)
 def rhs(t,y):
  return D/dx**2*(np.r_[y[1],y[:-1]]-2*y+np.r_[y[1:],0])+p*(-np.expm1(-np.exp(8*y)))
 ts=np.arange(0,20.01,.1)
 sol=solve_ivp(rhs,[0,.020001],np.zeros(n),t_eval=ts*.001,rtol=1e-10,atol=1e-13,method=method,jac_sparsity=diags([1.,1.,1.],[-1,0,1],shape=(n,n)))
 assert sol.success
 U=np.vstack((sol.y,np.zeros(len(ts))))
 assert np.max(np.diff(U,axis=0))<1e-9
 late=U[:,200];early=U[:,20]
 print(n,method,'q',gain,'min_ratio',np.min(early[:-1]/late[:-1]),'min_gradient',np.min(np.diff(early)/np.diff(late)))
 for dxFrac in [.125,.25,.375,.5,.75,1.]:
  i=round(n*dxFrac)
  for lag in [0,1,2]:
   center=U[0,np.maximum(np.arange(len(ts))-10*lag,0)];edge=U[i]
   signal=abs(center-edge)/(1+np.minimum(center,edge))
   rows.append([gain,n,method,dxFrac,lag,signal[40],signal[200],signal[40]/signal[200],center[40],edge[40],max(signal)])
   if n==512:print(dxFrac,lag,'4&20ms',round(signal[40],6),round(signal[200],6),round(signal[40]/signal[200],4))
   if n==512 and dxFrac==.25 and lag==2:
    np.savetxt('two_channels.csv',np.stack([ts,center,edge,signal],axis=1),delimiter=',',header='time_ms,center_delayed,inner_instant,contrast',comments='')
for n in [128,256,512]:solve(n,q,'BDF' if n!=256 else 'Radau')
with open('counter.csv','w',newline='') as s:
 c=csv.writer(s);c.writerow('q N method fraction LAG_ms contrast4 contrast20 ratio center4 inner4 maxcontrast'.split());c.writerows(rows)


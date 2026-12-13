import numpy as np,json
from pathlib import Path
import matplotlib.pyplot as plt
src=Path('../GDN-C01-019')
P=json.loads((src/'locked.json').read_text())
t,r,b=np.loadtxt('../GDN-C01-020/inputs.csv',delimiter=',',skiprows=1).T
eq=np.load('equilibria.npz')
names=eq.files[2:]
np.testing.assert_allclose(eq['t'],t)
r,S,q95,q0,V,Te,Oh,I=np.array([eq[n] for n in names]).transpose(1,0,2)
u=r*r
z,r0=P['z'],P['r0']
T=np.round(np.arange(.5925,.7976,.005),5)
W=np.loadtxt(src/'56171.csv',delimiter=',',skiprows=1,max_rows=1)[1:2]
c=P['C']*b*np.sqrt(r)/S*u/(1-u)/P['norm']
def solve(N):
 y=np.full(len(S),W[0]);out=[y]
 h=.001/N
 for i in range(len(t)-1):
  def rhs(x,v):
   R=r[:,i]+v*(r[:,i+1]-r[:,i]);C=c[:,i]+v*(c[:,i+1]-c[:,i])
   a=x/(250*R)
   G=a/(a*a+.0001)+a/(a*a+.0112)-.000225/a**3
   return 250*R*(z-(z+1.4)*a/np.sqrt(a*a+((z+1.4)/5)**2)+C*G)/(P['tau']*(R/r0)**2)
  for j in range(N):
   k=rhs(y,j/N);l=rhs(y+h*k/2,(j+.5)/N);p=rhs(y+h*l/2,(j+.5)/N)
   y=y+h*(k+2*l+2*p+rhs(y+h*p,(j+1)/N))/6
   assert min(y)>1
  out.append(y)
 return np.array(out)[np.rint((T-t[0])*1000).astype(int)]
Y=solve(8)
print('step',abs(Y-solve(4)).max())
np.savetxt('forecast.csv',np.c_[T,Y],delimiter=',',header='t,'+','.join(names),comments='')
te,w,_=np.loadtxt(src/'56171.csv',delimiter=',',skiprows=1).T
np.testing.assert_allclose(T,te)
E=Y[1:]-w[1:,None]
for i,name in enumerate(names):print(name,np.round([S[i].min(),S[i].max(),np.mean(E[:,i]**2)**.5,E[:,i].mean(),Y[-1,i],I[i,0],I[i,-1]],3))
np.savetxt('traces.csv',np.vstack([np.c_[np.full(len(t),i),t,r[i],S[i],q95[i],q0[i],V[i],Te[i],Oh[i],I[i]] for i in range(len(names))]),delimiter=',',header='index,t,rho2,s,q95,q_first,Vloop,Te_first_eV,Poh_W,I_rho049_kA',comments='',fmt='%.9g')
fig,axes=plt.subplots(3,1,figsize=(8,8),sharex=True,layout='constrained')
axes[0].plot(t,eq['obs'],'k--',label='Fig. 11b')
axes[1].axhline(7,color='k',ls='--')
axes[2].plot(T,w,'k.',label='TCV 56171')
for i in [0,1,3,6]:
 for ax,x,v in zip(axes,[t,t,T],[r[i],q95[i],Y[:,i]]):ax.plot(x,v,label=names[i])
for ax,l in zip(axes,['rho (q=2)','q95','W, mm']):ax.set_ylabel(l);ax.grid(alpha=.2)
axes[0].legend(ncol=3,fontsize=8)
axes[2].set_xlabel('t, s')
fig.savefig('result.png',dpi=155)

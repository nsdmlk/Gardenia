import numpy as np,json
from pathlib import Path
import matplotlib.pyplot as plt
src=Path('../GDN-C01-019')
P=json.loads((src/'locked.json').read_text())
t,r,b=np.loadtxt('../GDN-C01-020/inputs.csv',delimiter=',',skiprows=1).T
names=Path('shear.csv').read_text().splitlines()[0].split(',')[1:]
ts,*S=np.loadtxt('shear.csv',delimiter=',',skiprows=1).T
np.testing.assert_allclose(ts,t)
S=np.array(S);u=r*r
z,r0=P['z'],P['r0']
T=np.round(np.arange(.5925,.7976,.005),5)
W=np.loadtxt(src/'56171.csv',delimiter=',',skiprows=1,max_rows=1)[1:2]
c=P['C']*b*np.sqrt(r)/S*u/(1-u)/P['norm']
def solve(N):
 y=np.full(len(S),W[0]);out=[y]
 h=.001/N
 for i in range(len(t)-1):
  def rhs(x,v):
   R=r[i]+v*(r[i+1]-r[i]);C=c[:,i]+v*(c[:,i+1]-c[:,i])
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
for i,name in enumerate(names):print(name,np.round([S[i].min(),S[i].max(),np.mean(E[:,i]**2)**.5,E[:,i].mean(),Y[-1,i]],3))
fig,ax=plt.subplots(1,3,figsize=(13,4),layout='constrained')
v=np.loadtxt('profiles.csv',delimiter=',',skiprows=1)
for i in [0,9,10,11]:
 x=v[(v[:,0]==i)&np.isclose(v[:,1],t[0])]
 ax[0].plot(x[:,2],x[:,4:].sum(1)/1000,label=names[i])
 ax[1].plot(t,S[i])
 ax[2].plot(T,Y[:,i])
ax[0].set(yscale='log',ylim=(.01,30),xlabel='rho',ylabel='j at start, MA/m²')
ax[0].legend()
ax[1].set(xlabel='t, s',ylabel='s at q=2')
ax[2].plot(T,w,'k.',label='TCV 56171');ax[2].legend()
ax[2].set(xlabel='t, s',ylabel='W, mm')
fig.savefig('comparison.png',dpi=150)

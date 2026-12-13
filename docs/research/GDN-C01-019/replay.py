import json,numpy as np
from pathlib import Path
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
P=json.loads(Path('locked.json').read_text())
f,z=P['f'],P['z']
def J(x):return (1-f)*(1-(1-x*x)**(P['nu']+1))+f*(1-np.exp(-100*x*x))
x=brentq(lambda x:P['qa']*x*x-2*J(x),.01,1)
s=2-x*(J(x+1e-6)-J(x-1e-6))/2e-6/J(x)
c=P['C']*P['B']*np.sqrt(x)/s*(x*x/(1-x*x))**P['shape']/P['norm']
def rhs(t,y):
 u=y/(250*x)
 G=u/(u*u+.0001)+u/(u*u+.0112)-.000225/u**3
 return 250*x*(z-(z+1.4)*u/np.sqrt(u*u+((z+1.4)/5)**2)+c*G)/(P['tau']*(x/P['r0'])**2)
fig,axes=plt.subplots(2,2,figsize=(10,6),sharey=True,layout='constrained')
print(x,c,brentq(lambda w:rhs(0,w),25,75))
for ax,shot in zip(axes.flat,[56027,56171,56172,56173]):
 t,w,reference=np.loadtxt(str(shot)+'.csv',delimiter=',',skiprows=1).T
 def run(step):return solve_ivp(rhs,(t[0],t[-1]),[w[0]],t_eval=t,max_step=step,rtol=1e-9,atol=1e-10).y[0]
 y=run(.001)
 def rm(v):return np.sqrt(np.mean(((v-w)[1:])**2))
 print(shot,t[0],t[-1],len(t)-1,np.round([w[0],w[-1],y[-1],rm(y),rm(w[0]),rm(49.05812275),np.mean((y-w)[1:])],3),max(abs(y-run(.0005))))
 np.testing.assert_allclose(y,reference,atol=1e-6,rtol=0)
 ax.plot(t,w,'o-',ms=3,label='TCV');ax.plot(t,y,label='Gardenia',lw=2);ax.axhline(49.05812275,ls=':',color='gray',label='TCV 58477')
 ax.set(title='TCV '+str(shot),xlabel='t, s',ylabel='W, mm');ax.grid(alpha=.2)
axes[0,0].legend(fontsize=8)
fig.savefig('replay.png',dpi=155)

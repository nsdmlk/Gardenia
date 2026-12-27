"""Independent cosine Galerkin audit of B and D, plus stress cases."""
import numpy as np, csv
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from math import pi
env=np.genfromtxt('envelope.csv',delimiter=',',names=True)
q0=4.365363490834535
def experiment(n,W,d,p,shift=0.):
 x,bw=roots_legendre(max(320,6*n))
 L=W/2
 g=lambda x:np.exp(-((x*L-shift)/d)**2)
 b=.5*(g(x)+g(-x))
 modes=np.arange(1,2*n,2)
 mat=np.cos(np.outer(x,modes)*pi/2)
 source=mat.T*(bw*b*1e-3*q0*p/(np.sqrt(pi)*d))
 decay=(.1247/W*modes)**2
 def rhs(t,a):
  return source@(-np.expm1(-np.exp(np.minimum(8*(mat@a),10))))-decay*a
 ts=np.array([0,1,2,3,4,5,6,7,8,9,10,11,12,18,20,40])
 sol=solve_ivp(rhs,(0,40),np.zeros(n),method='Radau',t_eval=ts,atol=1e-14,rtol=1e-10)
 assert sol.success
 radii=np.arange(64)/64
 T=np.cos(np.outer(radii,modes)*pi/2)@sol.y
 con=lambda x,y:abs(x-y)/(1+min(x,y))
 early=con(T[0,2],T[16,4]);late=con(T[0,14],T[16,15])
 rel=T[0:64,1:13]/T[:,[-1]]
 lo=env['new'][(ts[1:13]*1000*1247**2)//1250**2]
 slopes=-np.diff(np.vstack((T,np.zeros(T.shape[1]))),axis=0)
 t=ts[1:13]/(125/124.7)**2
 envD=(1-np.exp(-1))*np.maximum(0,1-1.3*np.exp(-t)-2*np.exp(-9*t)/(1-np.exp(-16*t)))
 return [n,W,d,p,shift,early,late,early/late,np.min(rel-lo),np.min(slopes[:,1:13]/slopes[:,[-1]]-envD),max(abs(rhs(40,sol.y[:,-1])))]
rows=[]
for n in [24,48,96]:
 row=experiment(n,.1247,.01904,1)
 print(row[:8]);rows.append(row)
extra=[experiment(64,W,d,p) for W in [.10,.125] for d in [.009,.01904] for p in [.1,1,10]]
print('centred min slack value, gradient',np.min(np.array(extra)[:,8:10],axis=0))
assert np.min(np.array(extra)[:,8:10])>0
extra2=[experiment(80,.125,.009,1,x) for x in [.02,.04,.05]]
print('off axis slack value',np.array(extra2)[:,8])
assert min(z[8] for z in extra2)>0
rows+=extra+extra2
with open('galerkin.csv','w',newline='') as s:
 w=csv.writer(s);w.writerow('n W d p shift C4 C20 ratio value_slack D_centered_only late_residual'.split());w.writerows(rows)


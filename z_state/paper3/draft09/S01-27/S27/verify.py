"""Check post-pulse events independently of quadrature and the min routine."""
import math,csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def velocity(t,y):
 # SI free law, no call to data.sim or S25
 r=1.9/math.sqrt(6)
 return r*r/1021.7582426484306*(-3/r-y/(2.44*1.9**2)+math.sqrt(r/6.2)/2*(1/(y+(.01*r)**2/y)+1/(y+28*(.02*r)**2/y)-(.015*r)**2/y**3))
def hits(t,y):return y[0]-.012
hits.terminal=True
def rows(path):return list(csv.DictReader(open(path+'.csv')))
points=rows('endpoints')
U=brentq(lambda w:velocity(0,w),.016,.017)
times={};deviations=[]
for l in points:
 pair,m,s,x,y=(l[a] for a in ('pair','scheme','side','x_nm','y_ppm'))
 x,y=int(x),int(y)
 w=float(l['Wend_m'])
 assert .012<w<U and abs(float(l['incident_s'])-.099*(1+1e-6*y))<1e-12
 sol=solve_ivp(velocity,(.0531,6),[w],events=hits,method='DOP853',rtol=2e-13,atol=1e-16,max_step=.1)
 assert sol.status==1
 T=sol.t[-1];deviations.append(abs(T-float(l['T12_s'])))
 times[pair,m,s,x,y]=T
assert len(times)==204 and max(deviations)<1e-9
print('post-pulse check n, max seconds',len(times),max(deviations))
for r in rows('margins'):
 pair,m=r['pair'],r['scheme']
 b,p=int(r['x_nm']),int(r['y_ppm'])
 vals=np.array([[[times[pair,m,s,x,y]*1e6 for y in (-p,0,p)] for x in (-b,0,b)] for s in 'CH'])
 C,H=vals
 assert np.all(np.diff(vals,axis=1)>0) and np.all(np.diff(vals,axis=2)<0)
 for col,val in [('common_min_us',(C-H).min()),('common_max_us',(C-H).max()),('nominal_us',(C-H)[1,1]),('both_min_us',C.min()-H.max()),('width_min_us',C[:,1].min()-H[:,1].max()),('power_min_us',C[1].min()-H[1].max())]:
  assert abs(float(r[col])-val)<1e-4
 # Check the strict signs in the two smaller-separate-error comparisons.
 if (pair,b) in [('B',3),('S22',400)]:
  assert C.min()<H.max() and C[:,1].min()>H[:,1].max() and C[1].min()>H[1].max()
print('recomputed grid signs and extrema PASS')
s=rows('segment')
assert len(s)==12
for k in range(0,12,2):
 a,b=s[k:k+2]
 assert a['pair']==b['pair'] and a['method']==b['method']
 assert float(a['fraction'])<float(b['fraction'])
 for name in ['dt_us','dw_nm']:assert float(a[name])>0>float(b[name])
print('segment sign checks PASS')

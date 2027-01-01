import csv,numpy as np
from scipy.integrate import quad
from prep import levels,D,Aweights,ns,nf,delay,t0
with open('tests.csv') as f: rows=list(csv.DictReader(f))
assert len(rows)==17
for line in rows:
 assert all(np.isfinite(float(v)) for k,v in line.items() if k not in ('stage','method'))
def get(e):
 return [{k:float(v) for k,v in z.items() if k not in ('stage','method')} for z in rows if float(z['eps'])==e]
T,v,r=Aweights()
assert abs(v.sum())<1e-11
assert max(abs(T@v-r*np.array([2,3,-5])))<1e-16
for eps in [0,.001,.05]:
 z=get(eps)
 a=z[2];b=z[4]
 assert abs(a['dW1_nm']-b['dW1_nm']) < .00004
 assert abs(a['dA0']-b['dA0']) < 6e-9
 assert abs(a['dw0_nm'])<1e-6 and abs(b['dw0_nm'])<4e-6
 assert abs(b['dj0'])+abs(b['dJ0'])<2e-10
 if not eps:
  assert abs(a['peak_minus']-a['peak_plus'])<1e-10
  assert abs(a['mean_minus']-a['mean_plus'])<1e-10
  assert a['dA0']>0 and a['dW1_nm']<0
  continue
 tr=np.loadtxt('target_'+str(eps)+'.csv',skiprows=1,delimiter=',')
 assert np.max(abs(tr[-11:,1:4]-tr[-11:,4:]))<1e-8
 assert np.max(abs(tr[:,3]-tr[:,6]))>4
 for sign in [-1,1]:
  weights=levels(a['alpha'],eps,sign)
  assert weights.min()>0
  for i in [0,1]:
   ker=lambda t:ns*np.exp(-ns*t) if i==0 else ns*nf/(nf-ns)*(np.exp(-ns*t)-np.exp(-nf*t))
   y=sum(w*quad(lambda t:ker(t0-j*D-t)*np.sin(np.pi*t/D)**2,0,D,epsabs=1e-15)[0] for j,w in enumerate(weights))
   assert abs(y-tr[-1,(1 if sign<0 else 4)+i])<1e-13
 assert a['dA0']<0 and a['dW01_nm']>0 and z[-1]['dW01_nm']<0
 print(eps,'dA, dW(1ms), width residual, dW(.1ms) fault',a['dA0'],a['dW1_nm'],b['dw0_nm'],z[-1]['dW01_nm'])
print('PASS')

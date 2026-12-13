"""Independent witness validator and weighted matching lower bounds. No imports from minimum."""
import numpy as np
from pathlib import Path
from scipy.optimize import linear_sum_assignment
import csv
folder=Path(__file__).resolve().parent
a=np.loadtxt(folder.parents[1]/'src/gardenia/data/table2.csv',delimiter=',',skiprows=1)
def block(t):
 x=a[a[:,2]==t]
 return np.rint(4000*x[np.lexsort((x[:,1],x[:,0])),3:]).astype(int).reshape(10,6)
X,Y=block(0),block(2)
v=Y[:,None,:]-X[None,:,:]
def match(z):
 return int(z[linear_sum_assignment(z,maximize=True)].sum())
def bounds(c):
 d=v-c
 n=match(np.minimum((d<0).sum(2),(d>0).sum(2)))
 m=match(np.minimum(np.maximum(d,0).sum(2),np.maximum(-d,0).sum(2)))
 r=max(0,np.minimum(d.max(2),-d.min(2)).max())
 return n,m/4,r/8
b=np.array([bounds(c) for c in range(0,8001,2)])
assert list(b.min(0))==[3,285,51.75]
assert list(b[0])==[22,15124,525.5] and list(b[-1])==[22,2371,101]
assert list(np.where(b[:,2]==51.75)[0]/2)==[947.5]
with (folder/'corrections.csv').open() as f:rows=list(csv.DictReader(f))
orig=np.vstack((X,Y))
for name in sorted(set(r['case'] for r in rows)):
 z=orig.copy()
 for r in rows:
  if r['case']!=name:continue
  i=list(np.unique(a[:,0])).index(float(r['W0_m']))+10*(r['series']=='Y')
  k=2*int(r['channel'][1])+int(r['channel'][0]=='B')
  assert z[i,k]==4*float(r['original_ms'])
  z[i,k]+=int(4*float(r['delta_ms']))
  assert z[i,k]==4*float(r['corrected_ms'])
  c=int(4*float(r['clock_ms']))
 e=abs(z-orig)
 z[10:]-=c
 idx=np.argsort(z.sum(1))
 gaps=np.diff(z[idx],axis=0)
 assert gaps.min()>=0 and z.min()>0
 for group in [idx[idx<10],idx[idx>=10]]:assert np.all(np.diff(group)>0)
 print(name,np.count_nonzero(e),e.sum()/4,e.max()/4,'ties',np.sum(gaps==0))
 if name.startswith('count') or name in ('fewest','integer_strict'):assert gaps.min()>0
 if name=='minimax':assert e.max()==207 and np.count_nonzero(e)==6 and e.sum()==1140
 if name=='integer_strict':assert not np.any(e%4) and e.max()==208
print('PASS')

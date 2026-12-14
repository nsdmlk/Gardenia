from noise import obs
from itertools import combinations_with_replacement
import numpy as np
x,y=obs.astype(np.int64)
assert (np.diff(obs,axis=1)>0).all()
def parts(s):
 if not s:yield ();return
 for p in parts(s[1:]):
  yield ((s[0],),)+p
  for i,g in enumerate(p):yield p[:i]+((s[0],)+g,)+p[i+1:]
K=np.array(list(combinations_with_replacement(range(11),10)))
L=np.zeros((len(K),6),int);H=L+2000
for i,k in enumerate(K.T):
 L=np.maximum(L,(y[i]-np.vstack([x,y[i]]) )[k])
 H=np.minimum(H,(y[i]-np.vstack([y[i]-2000,x]))[k])
mask=(L<=H+207).all(1)&(L<=2103).all(1)&(H>=-103).all(1)
print(mask.sum())
all_k=K
K,L,H=K[mask],L[mask],H[mask]
print(K,L,H)
from fractions import Fraction as F
import csv
from pathlib import Path
names='A0 B0 A1 B1 A2 B2'.split()
assert len(K)==2 and (L[0]>H[0]).any()
assert np.array_equal(K[1],np.arange(1,11))
lo,hi=L[1],H[1]
def groups(p):
 return [(max(lo[list(g)]),min(hi[list(g)])) for g in p]
with Path(__file__).with_name('clock_groups.csv').open('w',newline='') as f:
 w=csv.writer(f)
 w.writerow(['groups','partition','intervals_ms','strict'])
 counts=[0]*7
 for p in parts(tuple(range(6))):
  bounds=groups(p)
  ok=all(l<h for l,h in bounds)
  counts[len(p)]+=int(ok)
  w.writerow([len(p),'|'.join('+'.join(names[i] for i in g) for g in p),'|'.join(f'{l}-{h}' for l,h in bounds),int(ok)])
print(counts)
def check(b,c):
 z=y*(b.denominator+b.numerator)-np.asarray(c)*b.denominator
 return min((z-x*b.denominator).min(),(x[1:]*b.denominator-z[:-1]).min())/b.denominator
print(check(F(0),[843,1052]*3))
b=F(207,65342-16921)
c=1051+16921*b
print(b,float(b),float(c),check(b,c))
print(check(F(43,10000),1124))
assert counts==[0,0,16,65,55,14,1]
assert check(b,c)==0 and check(F(43,10000),1124)>0
assert check(F(0),[843,1052]*3)==1
# Relax each affine constraint independently over [-b,b].
q,r=b.denominator,b.numerator
low=np.zeros(len(all_k),dtype=np.int64)
high=low+2000*q
for i,k in enumerate(all_k.T):
 lower=((y[i]-x)*q-r*y[i]).max(1)
 upper=((y[i]-x)*q+r*y[i]).min(1)
 low=np.maximum(low,np.append(lower,0)[k])
 high=np.minimum(high,np.insert(upper,0,2000*q)[k])
assert np.array_equal(all_k[low<=high],K[1:])
assert len(all_k)==184756
assert check(F(0),[500,1300]*3)==249
assert check(F(0),[843,1300,843,843,843,843])>0

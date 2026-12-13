"""Order test in integer milliseconds. Python standard library. Optional journal PDF via PyMuPDF."""
from pathlib import Path
import csv,sys,re
from decimal import Decimal as D
from itertools import product
root=Path(__file__).resolve().parents[2]
with (root/'src/gardenia/data/table2.csv').open(encoding='utf-8-sig') as f:
 rows=list(csv.DictReader(f))
data={}
for r in rows:
 key=tuple(D(r[k]) for k in ('w0_m','delay_seconds','offset_m'))
 assert key not in data
 z=[1000*D(r['t'+x+'_pub_seconds']) for x in 'AB']
 assert all(x==int(x) for x in z)
 data[key]=tuple(map(int,z))
W=sorted({k[0] for k in data})
assert len(W)==10 and len(data)==60
def line(w,t):
 return sum((data[w,t,D(i)/100] for i in range(3)),())
if len(sys.argv)>1:
 import pymupdf
 doc=pymupdf.open(sys.argv[1])
 txt=doc[8].get_text().replace('\r','')
 a=re.findall(r'^(0\.\d{4})$|^(\d+\.\d{3})\s*−\s*(\d+\.\d{3})\s*=',txt,re.M)
 seq=[]
 for w,p,q in a:
  if w:seq.append([D(w)])
  else:seq[-1].extend([1000*D(p),1000*D(q)])
 assert seq==[[w,*line(w,0),*line(w,2)] for w in W]
 print('journal 120/120')
def diff(i,j):return [a-b for a,b in zip(line(W[i],2),line(W[j],0))]
def bound(ch):
 # c in ms, e in ms per printed time. Open intervals shrink by 2e on each side.
 intervals=[]
 for i,j in product(range(10),repeat=2):
  v=[diff(i,j)[k] for k in ch]
  intervals.append((min(v),max(v),i,j))
 def witness(n):
  # n=4e. Endpoints measured in half ms.
  x=0;chain=[]
  while x<=4000:
   a,b,i,j=max((row for row in intervals if 2*row[0]+n<x),key=lambda row:row[1],default=(0,-1,0,0))
   if 2*b-n<=x:return False,x/2,chain
   chain.append((str(W[i]),str(W[j]),a,b))
   x=2*b-n
  return True,None,chain
 lo=-1;hi=40000
 while hi-lo>1:
  mid=(lo+hi)//2
  if witness(mid)[0]:lo=mid
  else:hi=mid
 print('channels',list(ch),'bound_ms',hi/4,'first_gap_c_ms',witness(hi)[1],'chain',witness(lo)[2] if lo>=0 else [])
for ch in [range(6),[0,1],[2,3],[4,5],[0,2,4],[1,3,5]]:bound(ch)
for c,step in [(0,1),(2000,0)]:
 counts=[]
 for i in range(10-step):
  v=diff(i,i+step)
  counts.append(min(sum(x>c+1 for x in v),sum(x<c-1 for x in v)))
 print('c_ms',c,'disjoint',counts,sum(counts))
 assert sum(counts)==22

# Maximum weight disjoint matching of delayed and immediate rows.
# The ignored band +/-1 ms accounts for independent +/-0.5 ms rounding.
from functools import lru_cache
def count(c,ch):
 weights=[]
 for i in range(10):
  row=[]
  for j in range(10):
   v=[diff(i,j)[k] for k in ch]
   row.append(min(sum(x>c+1 for x in v),sum(x<c-1 for x in v)))
  weights.append(row)
 @lru_cache(None)
 def best(i,mask):
  if i==10:return 0
  return max([best(i+1,mask)]+[v+best(i+1,mask|1<<j) for j,v in enumerate(weights[i]) if v and not mask>>j&1])
 return best(0,0)
cuts=sorted({0,2000}|{x+d for i,j in product(range(10),repeat=2) for x in diff(i,j) for d in (-1,1) if 0<x+d<2000})
grid=sorted(cuts+[(a+b)/2 for a,b in zip(cuts,cuts[1:])])
vals=[count(c,range(6)) for c in grid]
print('all clocks',len(grid),'minimum disjoint bound',min(vals),'example c_ms',grid[vals.index(min(vals))])
for ch in [range(6),[0,1],[2,3],[4,5]]:
 print('channels',list(ch),'disjoint at 0 and 2 s',[count(c,ch) for c in (0,2000)])

# Positive control: scalar dW/dt=-k_j after switching, common free displacement.
orig=data
data={}
for w,t,o in orig:
 vals=[]
 for s in range(2):
  rate=10+s+int(o*100)*2
  vals.append(int((w*10000+10*t)*rate+1000*t))
 data[w,t,o]=tuple(vals)
assert count(2000,range(6))==0
data=orig
for c in [0,2000]:
 best=max((min(c-min(diff(i,j)),max(diff(i,j))-c)/2,i,j) for i,j in product(range(10),repeat=2))
 print('fixed clock ms, pairwise lower bound ms, indices',c,best)
print('positive control passed')

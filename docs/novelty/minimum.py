"""Exact arithmetic in quarter-milliseconds. No fitted MRE. Run without -O."""
from pathlib import Path
from decimal import Decimal
from functools import lru_cache
import csv
root=Path(__file__).resolve().parent
def read():
 data={}
 with (root.parents[1]/'src/gardenia/data/table2.csv').open() as f:
  for row in csv.DictReader(f):
   w,t,o=(Decimal(row[k]) for k in ['w0_m','delay_seconds','offset_m'])
   z=[Decimal(row['t'+j+'_pub_seconds'])*1000 for j in 'AB']
   assert all(int(x)==x for x in z)
   data[w,t,o]=[int(x) for x in z]
 W=sorted({w for w,t,o in data})
 assert len(data)==60 and len(W)==10
 return W,*[[sum([data[w,t,Decimal(k)/100] for k in range(3)],[]) for w in W] for t in (0,2)]
W,X,Y=read()
D={(i,j):[a-b for a,b in zip(Y[i],X[j])] for i in range(10) for j in range(10)}
# Disjoint lower bounds. Opposite orientations have different costs.
def costs(d,c): # c in half-ms, returns number, twice L1, four times Linf
 v=[2*x-c for x in d]
 return min(sum(x>0 for x in v),sum(x<0 for x in v)),min(sum(max(x,0) for x in v),sum(max(-x,0) for x in v)),max(0,min(max(v),-min(v)))
def matching(c):
 edges=[[(j,costs(D[i,j],c)[0]) for j in range(10) if costs(D[i,j],c)[0]] for i in range(10)]
 @lru_cache(None)
 def opt(i,mask):
  if i==10:return 0
  return max([opt(i+1,mask)]+[n+opt(i+1,mask|1<<j) for j,n in edges[i] if not mask>>j&1])
 return opt(0,0)
cuts=sorted({0,2000}|{x for v in D.values() for x in v if 0<x<2000})
grid=sorted({2*x for x in cuts}|{a+b for a,b in zip(cuts,cuts[1:])})
L=[(matching(c),c/2) for c in grid]
print('count bound',len(grid),min(L),'at standard clocks',matching(0),matching(4000))
assert min(L)[0]==3
four=[(4,5),(5,6),(8,8),(9,9)]
def l1(c):return sum(costs(D[k],c)[1] for k in four)/2
# minimum of two affine costs on each segment is concave
assert min(l1(2*x) for x in cuts)==285
print('L1 certificate',min(l1(2*x) for x in cuts))
for c in [0,4000]:
 pairs=[(i,i+int(c==0)) for i in range(10-int(c==0))]
 a,b,d=zip(*(costs(D[k],c) for k in pairs))
 print('clock, count, sum, max',c/2,sum(a),sum(b)/2,max(d)/4)
 assert (sum(a),sum(b),max(d))==((22,30248,2102) if c==0 else (22,4742,404))
# Two extrema force c>=1051-2e and c<=844+2e near optimum.
assert min(D[5,6])==-2663 and max(D[5,6])==1051
assert min(D[9,9])==844 and max(D[9,9])==2081
assert (min(D[7,7]),max(D[7,7]))==(970,2202)
# At optimal c=947.5, opposite orientations cost > 2e on one channel.
for key in four:
 z=[4*x-3790 for x in D[key]]
 print(key,z)
 assert (max(z)>414) != (min(z)<-414)
# Generate monotone completions in a fixed merged order. All checks use integers.
with (root/'corrections.csv').open('w',newline='') as fp:
 wr=csv.writer(fp)
 wr.writerow('case,clock_ms,series,W0_m,channel,original_ms,delta_ms,corrected_ms'.split(','))
 def witness(name,c,mode,extra=0):
  c=int(4*c)
  # Y after its X except for selected same-width swaps at clock 2s
  seq=[]
  for i in range(10):
   nodes=[('X',i),('Y',i)]
   if c==8000:
    v=D[i,i]
    def cost(sign):
     z=[max(sign*(x-2000),0) for x in v]
     return sum(x>0 for x in z) if mode=='count' else sum(z) if mode=='sum' else max(z)
    if cost(1)<=cost(-1):nodes.reverse()
   seq.extend(nodes)
  raw=[[4*x-(c if q=='Y' else 0) for x in (X if q=='X' else Y)[i]] for q,i in seq]
  tab=[v[:] for v in raw]
  for i in range(19):
   for j in range(6):
    gap=raw[i][j]-raw[i+1][j]
    if gap<=0:continue
    if name=='integer_strict' and gap<207:gap+=1
    if mode=='max' and gap>207:
     tab[i][j]-=gap//2+extra
     tab[i+1][j]+=gap//2+extra
    elif seq[i][0]=='Y':tab[i][j]-=gap+extra
    else:tab[i+1][j]+=gap+extra
  n=s=m=0
  for i,(q,k) in enumerate(seq):
   for j,ch in enumerate(['A0','B0','A1','B1','A2','B2']):
    x=tab[i][j]
    assert x>0 and (not i or x>=tab[i-1][j]+int(extra>0)),(name,i,j)
    delta=x-raw[i][j]
    if name=='integer_strict':assert delta%4==0
    if delta:
     n+=1;s+=abs(delta);m=max(m,abs(delta))
     orig=(X if q=='X' else Y)[k][j]
     wr.writerow([name,c/4,q,W[k],ch,orig,delta/4,orig+delta/4])
  print(name,c/4,n,s/4,m/4)
  return n,s/4,m/4
 assert witness('minimax',947.5,'max')==(6,285,51.75)
 assert witness('minsum',947.5,'sum')==(4,285,103.5)
 assert witness('fewest_weak',1051,'count')==(3,424,207)
 assert witness('fewest',1051.5,'count',2)==(3,427,208)
 for c,n,s,m in [(0,22,15124,525.5),(2000,22,2371,101)]:
  assert witness('count'+str(c),c,'count',4)[0]==n
  assert witness('sum'+str(c),c,'sum')[1]==s
  assert witness('max'+str(c),c,'max')[2]==m
 assert witness('integer_strict',947.5,'max',1)[2]==52

"""Adversarial audit. No changes to the production model or published data."""
import csv
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[2]
a=np.loadtxt(root/'src/gardenia/data/table2.csv',delimiter=',',skiprows=1)
def times(d):
 b=a[a[:,2]==d]
 return np.rint(1000*b[np.lexsort((b[:,1],b[:,0])),3:]).astype(int).reshape(10,6)
X,Y=times(0),times(2)
W=np.unique(a[:,0])*1000
assert np.all(np.diff(X,axis=0)>0) and np.all(np.diff(Y,axis=0)>0)
def intervals(ch,scale=1):
 D=Y[:,None,ch]-scale*X[None,:,ch]
 return sorted(zip(D.min(2).flat,D.max(2).flat))
def union(iv):
 out=[]
 for l,h in iv:
  if l>=h:continue
  if not out or l>=out[-1][1]:out.append([l,h])
  else:out[-1][1]=max(h,out[-1][1])
 return out
for ch in [slice(None),slice(0,2),slice(2,4),slice(4,6),slice(None,None,2),slice(1,None,2)]:
 iv=intervals(ch)
 print(ch,[(int(l),int(h)) for l,h in union(iv) if h>0 and l<2000])
print('max margin ms at 0,2000',*[max(min(c-l,h-c) for l,h in intervals(slice(None)))/2 for c in [0,2000]])
print('same-row maximum, preceding gap limit',np.max(Y-X),np.min(Y[1:]-X[:-1]))
# An explicit scalar countermodel outside the original assumptions.
# Free dW/dt=-0.5 mm/s. T_j interpolates time-to-go in seconds.
# active dW/dt=-1/T_j'(W). Piecewise linear T gives piecewise constant speeds.
for c,k in [(2203,1),(2000,1.02)]:
 U=W-1
 x=np.r_[0,np.column_stack([U,W]).ravel()]
 z=np.vstack([np.zeros(6),np.stack([(Y-c)/k,X],axis=1).reshape(20,6)])/1000
 assert np.all(np.diff(x)>0) and np.all(np.diff(z,axis=0)>0)
 speeds=np.diff(x)[:,None]/np.diff(z,axis=0)
 rebuilt=np.cumsum(np.diff(x)[:,None]/speeds,axis=0)
 assert np.allclose(rebuilt[1::2]*1000,X) and np.allclose(rebuilt[::2]*1000*k+c,Y)
 print('countermodel',c,k,'speed range mm/s',speeds.min(),speeds.max())
# Each i can have its own c_i but all six channels still share U_i.
for i in range(10):
 d=Y[i]-X
 gaps=[(max(0,d[k+1].max() if k<9 else 0),min(2000,d[k].min() if k>=0 else 2000)) for k in range(-1,10)]
 print('row',W[i],[(float(l),float(h)) for l,h in gaps if l<=h])
# Fit to DELAY INCREMENTS only, using fixed independent Gardenia predictions.
with (root/'docs/closure/evidence/extended/table2_comparison.csv').open() as fp:
 rows=list(csv.DictReader(fp))
def model(d):
 selected=sorted((r for r in rows if float(r['delay_seconds'])==d),key=lambda r:(float(r['w0_m']),float(r['offset_m'])))
 return np.array([[float(r[j+'_t_post_seconds']) for j in 'AB'] for r in selected]).reshape(10,6)
A,B=model(0),model(2)
rms=lambda v:np.mean(v**2)**.5
e=(Y-X)/1000-(B-A)
print('mean clock, rms clock 0,2,2.203,free',e.mean(),*[rms(e-c) for c in (0,2,2.203,e.mean())])
print('scale 1.02',rms(e-2-.02*B))
for j in range(6):print('channel',j,'mean,std',e[:,j].mean(),e[:,j].std())
# Independent of the width-specific clock: i=195.2 only
assert list(Y[8]-X[9])==[-572,944,-1156,771,-2780,-594]
assert list(Y[8]-X[8])==[1672,2081,1457,2134,915,1622]
# Even a delay-specific clock for each offset suffices to bypass the order test
c=np.repeat([1200,1100,500],2)
assert np.all(Y-c>X) and np.all(Y[:-1]-c<X[1:])
# Common rescaling of delayed times alone at clock=2 seconds
print('k interval for shrinkage',np.max((Y-2000)/X),np.min((Y[1:]-2000)/X[:-1]))
# Restrict to one width and two channels B0 and A2
print('195.2 only: margin', (944-915)/4)
# Minimal two-channel witness, allowing arbitrary clocks per delayed width.
assert [(int((Y[8]-X[k])[1]),int((Y[8]-X[k])[4])) for k in (9,8)]==[(944,-2780),(2081,915)]
# Test reported order bound by exhaustive possible merges of two increasing lists.
# A common ordering requires Y_i-c to fit within one gap of the X list in every channel.
def possible(c,eps):
 lo,hi=0,0
 for i in range(10):
  # Forced X < Y and forced X > Y limit how many immediate entries can precede delayed row i.
  z=Y[i]-c-X
  lo=max(lo,int(np.sum(np.max(z,axis=1)>2*eps)))
  hi=10-int(np.sum(np.min(z,axis=1)<-2*eps))
  if lo>hi:return False
 return True
assert not any(possible(k/2,51.749) for k in range(4001))
assert possible(947.5,51.75)
print('Independent merge test passed')

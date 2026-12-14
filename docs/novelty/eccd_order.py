from eccd_inverse import *

def run(n):
 w,d,r=grid(n)[:,60:]
 def t(g):
  den=r+d*np.asarray(g)[...,None]
  assert den.min()>0
  return (w/den).sum(-1)
 y=t(1)
 # Y minus predicted time bias of multiplying the delayed CD term by g
 def adjusted(g):return (Y+y-t(g)).reshape(10,6)
 x=X.reshape(10,6)
 results=[]
 for a,b in [(0,0),(2000,2000),(0,2000)]:
  def window(gl,gu):
   low=np.maximum.accumulate(adjusted(gl),axis=0)
   high=np.minimum.accumulate(adjusted(gu)[::-1],axis=0)[::-1]
   # k immediate points before delayed point i
   l=np.column_stack(((low[:,None,:]-x).max(2),np.full(10,a)))
   h=np.column_stack((np.full(10,b),(high[:,None,:]-x).min(2)))
   # earliest available insertion at each c. endpoints suffice.
   for c in np.unique(np.clip(l,a,b)):
    k=(l[:,:10]>c).sum(1)
    if np.all(h[np.arange(10),k]>=c):return c,k
  def feasible(e):return window(1-e,1+e)
  def search(direction,l=0.,h=.2):
   g1,g2=sorted([1+direction*l,1+direction*h])
   if not window(g1,g2):return None
   if h-l<1e-9:
    g=1+direction*(h+1e-8)
    witness=window(g,g)
    assert witness and np.all(np.diff(adjusted(g),axis=0)>0)
    return l,h+1e-8,witness
   m=(l+h)/2
   return search(direction,l,m) or search(direction,m,h)
  for direction in [-1,1]:
   print('shared',direction,search(direction))
  left,right=0.,.20
  assert feasible(right) and not feasible(left)
  for _ in range(48):
   e=(left+right)/2
   if feasible(e):right=e
   else:left=e
  c,k=feasible(right)
  assert np.all(np.diff(k)>=0)
  lo=np.vstack([np.zeros(6),x])[k]
  hi=np.vstack([x,np.full(6,np.inf)])[k]
  target=np.clip(adjusted(1)-c,lo,hi)
  assert np.all(np.diff(target,axis=0)>=0)
  gs=[]
  for i,val in enumerate(target.ravel()):
   g=brentq(lambda g:adjusted(g).flat[i]-c-val,.8,1.2,xtol=1e-14)
   gs.append(g)
   results.append([a,b,c,*labels[i],g,val])
  print(n,a,b,c,k,right,min(gs),max(gs),sum(abs(np.array(gs)-1)>1e-10))
  assert abs(max(abs(np.array(gs)-1))-right)<1e-10
  assert np.allclose(adjusted(np.array(gs))-c,target,atol=1e-7,rtol=0)
 return results
if __name__=='__main__':
 a=run(24)
 b=run(48)
 assert np.max(abs(np.array(a)[:,6:].astype(float)-np.array(b)[:,6:].astype(float)))<1e-6
 with (root/'eccd_order.csv').open('w',newline='') as fp:
  w=csv.writer(fp)
  w.writerow('clock_min_ms clock_max_ms clock_ms W0_m offset_m scenario gain corrected_post_ms'.split())
  w.writerows(b)


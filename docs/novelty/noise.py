import numpy as np,csv
from pathlib import Path
from scipy.stats import norm
root=Path(__file__).resolve().parent
def read(file):
 with file.open() as fp:return list(csv.DictReader(fp))
data=read(root.parent/'closure/evidence/extended/table2_comparison.csv')
def load(label):
 return np.array([[[1000*float(row[label.format(k)]) for k in 'AB'] for row in sorted([a for a in data if float(a['delay_seconds'])==d],key=lambda a:(float(a['w0_m']),float(a['offset_m'])))] for d in (0,2)]).reshape(2,10,6)
obs=np.rint(load('t{}_pub_seconds'))
assert np.array_equal(obs,np.rint(np.array([[1000*float(a['t'+k+'_pub_seconds']) for k in 'AB'] for d in (0,2) for a in read(root.parents[1]/'src/gardenia/data/table2.csv') if float(a['delay_seconds'])==d]).reshape(obs.shape)))
def corrected(name):
 a=obs.copy()
 for r in read(root/'corrections.csv'):
  if r['case']==name:
   i=sorted(set(float(t['w0_m']) for t in data)).index(float(r['W0_m']))
   k=2*int(r['channel'][1])+int(r['channel'][0]=='B')
   a[int(r['series']=='Y'),i,k]=float(r['corrected_ms'])
 return a
def metrics(a):
 # a is [sample,series,width,channel] in integer ms
 d=a[:,1,:,None,:]-a[:,0,None,:,:]
 L=d.min(-1).reshape(len(a),100);H=d.max(-1).reshape(len(a),100)
 # The forbidden intervals shrink by 2e on each side.
 # Closed intervals for >= threshold, open for > threshold.

 l,h=L,H
 def covers(m,closed):
  left=l+m;right=h-m
  left_ok=left<=0 if closed else left<0
  reach=np.where(left_ok,right,-np.inf).max(1)
  for _ in range(100):
   more=left<=reach[:,None] if closed else left<reach[:,None]
   nxt=np.where(more,right,-np.inf).max(1)
   if np.array_equal(nxt,reach):break
   reach=nxt
  else:raise ArithmeticError
  return reach>=2000 if closed else reach>2000
 out=[covers(1,False),covers(103.5,True)]
 for c,step,m in [(0,1,1051),(2000,0,202)]:
  out.append(np.minimum(c-L,H-c).max(1)>=m)
  v=d[:,np.arange(10-step),np.arange(step,10)]-c
  out.append(np.minimum((v>1).sum(2),(v< -1).sum(2)).sum(1)>=22)
 return np.column_stack(out)
def upper(s,e):
 return min(1.,600*norm.sf((2*e-1)/(np.sqrt(2)*s)))
def main():
 assert metrics(obs[None]).all()
 rng=np.random.default_rng(20261213)
 bases=dict(boundary=corrected('minimax'),strict=corrected('integer_strict'),post=load('{}_t_post_seconds'),event=load('{}_t_event_seconds'),tight0=corrected('max0'),tight2=corrected('max2000'))
 for k,a in bases.items():
  print(k,metrics(np.rint(a)[None]))
  assert not metrics(np.rint(a)[None])[0,0]
 names=['any_free','large_free','large_0','count_0','large_2','count_2','joint_0','joint_2','joint_all']
 with (root/'noise.csv').open('w',newline='') as f:
  wr=csv.writer(f);wr.writerow(['base','noise','level','n',*names])
  for k,a in bases.items():
   for law,levels in [('iid_ms',[1,5,10,20,30,50,100,200,500]),('iid_percent',[.1,.5,1,2,5,10]),('paired_ms',[10,30,50,100,200]),('bounded_ms',[10,50,100,200])]:
    for s in levels:
     total=np.zeros(len(names),dtype=int)
     for _ in range(20):
      size=(500,2,10,6)
      err=rng.uniform(-s,s,size) if law=='bounded_ms' else rng.standard_normal(size)*s
      if law=='iid_percent':err*=a/100
      if law=='paired_ms':err=np.sqrt(.1)*err+np.sqrt(.9)*s*rng.standard_normal((500,1,10,6))
      z=metrics(np.rint(a+err))
      j0=z[:,1]&z[:,2]&z[:,3]
      j2=z[:,1]&z[:,4]&z[:,5]
      total+=np.column_stack([z,j0,j2,j0&j2]).sum(0)
     wr.writerow([k,law,s,10000,*total])
    f.flush()
 for s in (5,10,15,20,30):print(s,[upper(s,e) for e in (51.75,525.5,101)])
if __name__=='__main__':main()


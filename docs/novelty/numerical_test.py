"""Numerical falsification experiment using Gardenia v1.2, not the authors' solver."""
from pathlib import Path
import numpy as np,csv,json
from scipy.integrate import solve_ivp
from gardenia.physics.mre import MagneticIsland,MREParameters
root=Path(__file__).resolve().parents[2]
src=root/'docs/closure/evidence/extended'
tau=json.loads((src/'calibration.json').read_text())['tau_r_seconds']
with (src/'table2_comparison.csv').open() as fp: rows=list(csv.DictReader(fp))
def subset(d):return sorted([r for r in rows if float(r['delay_seconds'])==d],key=lambda r:(float(r['w0_m']),float(r['offset_m'])))
def values(d,field):
 return np.array([[float(r[('t' if field=='_pub_seconds' else '')+k+field]) for k in 'AB'] for r in subset(d)]).reshape(10,6)
obs=values(2,'_pub_seconds')-values(0,'_pub_seconds')
base=values(2,'_t_event_seconds')-values(0,'_t_event_seconds')
def mixed(d):
 return np.sum((d.min(1)<1.999)&(d.max(1)>2.001))
def run(tol,limit,split):
 def event(t,y):return y[0]-.001
 event.terminal=True
 def one(r,k,d):
  off=MagneticIsland(MREParameters(),k,float(r['offset_m']),False)
  on=MagneticIsland(off.parameters,k,off.offset_m)
  w=float(r['w0_m'])
  def rhs(t,y):return [(off if t<d else on)(0,max(y[0],.001))/tau]
  kw=dict(rtol=tol,atol=tol*.001,max_step=limit)
  if split and d:
   w=solve_ivp(lambda t,y:[off(t,y[0])/tau],(0,d),[w],**kw).y[0,-1]
  sol=solve_ivp(rhs,(d if split else 0,100),[w],events=event,**kw)
  assert sol.status==1
  return sol.t[-1]
 return np.array([[[one(r,k,d) for k in 'AB'] for r in subset(d)] for d in [0,2]]).reshape(2,10,6)
def rms(v):return np.sqrt(np.mean(v**2))
print('observed mixed rows',mixed(obs),'base',mixed(base),'RMS',rms(base-obs))
with open(Path(__file__).with_name('numerics.csv'),'w',newline='') as f:
 writer=csv.writer(f)
 writer.writerow(['rtol','max_step_s','split','mixed_rows','RMS_increment_vs_table_s','RMS_increment_vs_base_s','max_time_error_vs_base_s'])
 for tol,step in [(1e-3,5),(1e-3,.5),(1e-5,5),(1e-7,5),(1e-9,5)]:
  for split in [False,True]:
   x,y=run(tol,step,split)
   err=np.stack([x,y])-np.stack([values(d,'_t_event_seconds') for d in [0,2]])
   arr=[tol,step,split,mixed(y-x),rms(y-x-obs),rms(y-x-base),np.max(abs(err))]
   writer.writerow(arr);print(arr[:4],np.round(arr[4:],6))


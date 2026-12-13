"""Cycle 1B diagnostics only. No overrides to the production configuration."""
import csv
from scipy.integrate import solve_ivp
checks=[]
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from gardenia.physics.mre import MagneticIsland,MREParameters
import yaml
here=Path(__file__).resolve().parent
root=here.parents[1]
cfg=yaml.safe_load((root/'configs/mre_pair.yaml').read_text())
p=MREParameters(**cfg['physics'])
stop=cfg['solver']['w_stop_m']
widths=np.loadtxt(root/'src/gardenia/data/table2.csv',delimiter=',',skiprows=1)
widths=widths[(widths[:,1]==0)&(widths[:,2]==0),0]
models=[MagneticIsland(p,k) for k in 'AB']
def times(w,par='base',delta=0):
 f=1+delta/100
 if par=='W0':w*=f
 if not widths.min()-1e-12<=w<=widths.max()+1e-12:return [None]*3
 bs=f if par in ('beta_p','Lq') else 1/f if par=='Lp' else 1.
 cd=f if par in ('I_CD','eta_CD','Lq') else 1.
 check=w if par!='W0' else w/f
 result=[]
 for model in models:
  def speed(x):
   d=model.diagnostics(x)
   return -p.rs**2*(d['D_class_per_m']+bs*d['D_bs_per_m']+cd*d['D_cd_per_m'])
  # Check both sides of the discontinuity and refine any interior minimum.
  from scipy.optimize import minimize_scalar
  cuts=[stop,model.breakpoint,w]
  val=0.
  for a,b in zip(cuts,cuts[1:]):
   grid=np.linspace(a,np.nextafter(b,a),257)
   z=np.array([speed(x) for x in grid])
   if min(z)<=0:val=None;break
   for i in np.flatnonzero((z[1:-1]<z[:-2])&(z[1:-1]<z[2:]))+1:
    if minimize_scalar(speed,bounds=(grid[i-1],grid[i+1]),method='bounded').fun<=0:
     val=None;break
   if val is None:break
   val+=quad(lambda x:1/speed(x),a,b,epsabs=1e-13,epsrel=1e-10)[0]
  if val and abs(check-.1247)<1e-10:
   def event(t,y):return y[0]-stop
   event.terminal=True
   sol=solve_ivp(lambda t,y:[-speed(max(stop,y[0]))],(0,.2),[w],events=event,method='DOP853',rtol=1e-10,atol=1e-12,max_step=.0002)
   assert sol.status==1
   checks.append(abs(sol.t[-1]/val-1))
  result.append(val)
 a,b=result
 return [a,b,a/b if a and b else None]
rows=[]
for w in widths:
 base=times(w)
 for par in ['base','W0','Lq','Lp','eta_CD','beta_p','I_CD']:
  for d in ([0] if par=='base' else [-20,-10,-5,5,10,20]):
   a=base if not d else times(w,par,d)
   status='outside' if not any(a) and par=='W0' else 'blocked' if None in a else 'ok'
   rows.append([w,par,d,status,*a,*[100*(v/ref-1) if v else None for v,ref in zip(a,base)]])
   if w==.1247 and d in (-5,5,-20,20) and par!='I_CD':print(par,d,status,[round(v,3) if v is not None else '-' for v in rows[-1][-3:]])
assert len(rows)==370
for a,b in zip([r for r in rows if r[1]=='I_CD'],[r for r in rows if r[1]=='eta_CD']):assert a[2:]==b[2:]
from collections import Counter
print(Counter(r[3] for r in rows))
print([(r[0],r[1],r[2]) for r in rows if r[3]=='blocked'][:10])
with (here/'H5.csv').open('w',newline='') as fp:
 wr=csv.writer(fp);wr.writerow('W0_m,parameter,delta_pct,status,s_A,s_B,ratio,change_A_pct,change_B_pct,change_ratio_pct'.split(','));wr.writerows(rows)

print('DOP853 vs quad',len(checks),max(checks))
assert max(checks)<1e-5
for par in ('W0','Lq','Lp','eta_CD','beta_p','I_CD'):
 m=np.array([np.abs(v[-3:]) for v in rows if v[1]==par and abs(v[2])==5 and v[3]=='ok'])
 print(par,len(m),np.round(m.mean(0),3))

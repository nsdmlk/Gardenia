"""Inverse diagnostic only. Run from an installed Gardenia environment."""
from pathlib import Path
import csv,json
import numpy as np
from scipy.optimize import brentq
from gardenia.physics.mre import MagneticIsland,MREParameters
from noise import load,root,data
tau=json.loads((root.parent/'closure/evidence/extended/calibration.json').read_text())['tau_r_seconds']
X,Y=load('t{}_pub_seconds').reshape(2,-1)
U=load('{}_w_at_on_m').reshape(2,-1)/1000
ref=load('{}_t_post_seconds').reshape(2,-1)
labels=[(r['w0_m'],r['offset_m'],k) for r in sorted([a for a in data if float(a['delay_seconds'])==2],key=lambda a:(float(a['w0_m']),float(a['offset_m']))) for k in 'AB']
def grid(n):
 z,v=np.polynomial.legendre.leggauss(n)
 out=[]
 for u,(_,offset,k) in zip(U.flatten(),labels*2):
  m=MagneticIsland(MREParameters(),k,float(offset))
  edges=[.001,.002,.005,.01,m.breakpoint,.08,u]
  w=np.concatenate([(a+b+(b-a)*z)/2 for a,b in zip(edges,edges[1:])])
  weights=np.outer(np.diff(edges)/2,v).flatten()*1000*tau/m.parameters.rs**2
  rows=[m.diagnostics(t) for t in w]
  out.append([weights,[-r['D_cd_per_m'] for r in rows],[-r['D_class_per_m']-r['D_bs_per_m'] for r in rows]])
 return np.transpose(out,(1,0,2))
def calc(n):
 weights,cd,rest=grid(n)
 def times(g,ix=slice(None)):
  den=rest[ix]+np.asarray(g)[...,None]*cd[ix]
  assert den.min()>0
  return (weights[ix]/den).sum(-1)
 def inv(t,i):
  return brentq(lambda g:times(g,i)-t,.6,1.6,xtol=1e-14)
 x,y=times(1).reshape(2,-1)
 print('ref err ms',abs(ref-[x,y]).max())
 assert abs(ref-[x,y]).max()<.1
 base=np.array([inv(t,i) for i,t in enumerate(X)])
 from scipy.optimize import minimize_scalar
 def rms(v):return np.sqrt(np.mean(v**2))
 delta=Y-X+x-y
 for clock in [0.,2000.]:
  sol=minimize_scalar(lambda g:rms(clock-delta+times(g,slice(60,None))-y),bounds=(.6,1.6),method="bounded")
  print("least squares",clock,sol.x,sol.fun)
 slope=np.dot(Y,2000-delta)/np.dot(Y,Y)
 print("clock",delta.mean(),rms(delta-delta.mean()),"scale Y at 2s",slope,rms(delta+Y*slope-2000))
 assert delta.mean()>2000 and (Y@(delta+slope*Y-2000))**2<1 and np.mean(delta+slope*Y)>2000
 result=[]
 for mode in ['increment','absolute']:
  def shifts(g):
   if mode=='increment':return Y-X+x-times(g,slice(60,None))
   return Y-times(base*g,slice(60,None))
  def gap(e):return max(0,shifts(1-e).max())-min(2000,shifts(1+e).min())
  e=brentq(gap,0,.35)
  c=round(max(0,shifts(1-e).max()),6)
  for clock in sorted(set([0.,2000.,float(c)])):
   target=(Y-X+x if mode=='increment' else Y)-clock
   mult=np.array([inv(t,i+60) for i,t in enumerate(target)])
   g=mult if mode=='increment' else mult/base
   if clock==c:assert abs(abs(g-1).max()-e)<1e-9
   def err(f):return clock-shifts(f)
   f=brentq(lambda a:err(a).min()+err(a).max(),min(g),max(g))
   print(mode,round(clock,5),np.round([g.min(),g.max(),f,abs(err(f)).max(),np.sqrt(np.mean(err(1)**2)),np.sqrt(np.mean(err(f)**2))],6),labels[g.argmin()],labels[g.argmax()])
   for i,label in enumerate(labels):
    result.append([mode,clock,*label,base[i],mult[i],g[i],f,err(f)[i],err(1)[i]])
 return result
if __name__=='__main__':
 a=calc(24)
 b=calc(48)
 print('convergence',np.max(abs(np.array(a)[:,5:].astype(float)-np.array(b)[:,5:].astype(float)),axis=0))
 with (root/'eccd_inverse.csv').open('w',newline='') as fp:
  w=csv.writer(fp)
  w.writerow('mode clock_ms W0_m offset_m scenario gain_X_absolute gain_Y ratio common_minimax residual_common_ms residual_unit_ms'.split())
  w.writerows(b)


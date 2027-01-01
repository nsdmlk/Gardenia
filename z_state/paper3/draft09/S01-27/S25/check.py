import csv,numpy as np
from run import f,r,coef
from scipy.integrate import quad
def rows(file,n):
 with open(file+'.csv') as st:t=list(csv.DictReader(st))
 assert len(t)==n and all(None not in z and None not in z.values() for z in t)
 return t
R=rows('results',122);E=rows('extra',21);H=rows('stress',16);W=rows('width',8)
S=rows('initial',12);D=rows('direct',8)
for m,p in zip(S[::2],S[1::2]):
 assert float(m['A'])>float(p['A'])
 for z in m,p:assert abs(float(z['residual_nm']))<1e-4 and float(z['grad'])<1.8
 for k in ['j','J']:assert abs(float(m[k])-float(p[k]))<1e-9
for z in R+E+H+W:
 P=1.98*dict(p99=.99,p101=1.01).get(z['tag'],1) if z['tag']!='weak' else .4
 F=z['name'] in ['rise','hold']
 for side in 'CH':
  a,t=map(float,(z['abs'+side+'_s'],z['inc'+side+'_s']))
  assert 0<a<t and z[side] in ['hit','growth']
  if F:
   v=float(z['t'+side.lower()+'_s'])
   energy=P*(v-(.00005 if z['name']=='rise' else 0))
   assert v<1
  else:
   energy=P*dict(p=.00013,a=.00013,box=.05,ramp=.05,weak=.10)[z['name']]
   assert (float(z['rem'+side+'_um'])<0)==(z[side]=='hit')
  assert abs(energy-t)<1e-12
 assert z['H']==z['C']
 if z['C']=='hit':
  assert 0<float(z['diff_s'])<float(z['tc_s'])<60
  if F:assert abs(float(z['incDiff_s'])-P*float(z['diff_s']))<1e-13
  else:
   assert float(z['incDiff_s'])==0
   u=float(z['root_mm'])/1000
   c,h=[u+float(z['rem'+s+'_um'])*1e-6 for s in 'CH']
   eta=float(z['tag'][3:]) if z['tag'].startswith('mre') else 0.
   alt=quad(lambda w:-1/(f(w)-3*eta*coef/r),h,c,epsabs=1e-13)[0]
   assert abs(alt-float(z['diff_s']))<5e-10
for z in R[:72]:
 assert (z['C']=='growth')==(z['name'] in ['a','p'] and z['off_um']!='3')
for z in R[98:]:
 ref=next(t for t in R[:72] if [z[k] for k in ['off_um','pair','name']]==[t[k] for k in ['off_um','pair','name']])
 dd=abs(float(z['diff_s'])-float(ref['diff_s']))
 dt=abs(float(z['tc_s'])-float(ref['tc_s']))
 assert dd<max(3e-6,0.002*float(ref['diff_s'])) and dt<.00025
 print(z['pair'],z['name'],z['N'],z['method'],'absolute cold us / paired us',round(dt*1e6,6),round(dd*1e6,7))
for a,b in zip(D[::2],D[1::2]):
 assert abs(float(a['max_dW_nm'])-float(b['max_dW_nm']))<1e-8
for pair in ['S22','B']:
 for name in ['ramp','rise']:
  a,b=[z for z in W if z['pair']==pair and z['name']==name]
  slope=(float(b['tc_s'])-float(a['tc_s']))/2
  z=next(t for t in R[:72] if t['off_um']=='500' and t['name']==name and t['pair']==pair)
  print(pair,name,'slope us/um and equivalent nm',slope*1e6,1000*float(z['diff_s'])/slope)
T=rows('tight',6)
for a,b in zip(T[::2],T[1::2]):
 assert a['side']=='C' and b['side']=='H'
 delta=float(a['t_s'])-float(b['t_s'])
 assert 0.182e-6 < delta < 0.184e-6
 assert abs(float(a['inc_s'])-float(b['inc_s'])-.4*delta)<1e-14
 print(a['scheme'],a['N'],'weak B rise microseconds',delta*1e6)
for z in S:
 assert 0<float(z['pmax'])<.164
for z in R+E+H+W:
 if z['tag']=='weak':
  assert max(float(z['maxC']),float(z['maxH']))<.03
print('PASS')

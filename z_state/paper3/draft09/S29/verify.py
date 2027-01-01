"""Independent quadrature of the free clock and consistency checks."""
import csv,mpmath as mp
mp.mp.dps=36
def read(name):
 with open(name+'.csv') as f:return list(csv.DictReader(f))
ref=read('reference');xs=read('individual');gs=read('gaps')
assert len(xs)==64 and len(gs)==32
assert len({(z['method'],z['model'],z['pair']) for z in gs})==32
for z in xs:
 assert .015<float(z['off_w'])<.0162 and .012<float(z['end_w'])<float(z['star_w'])<float(z['off_w'])
 assert 0<float(z['star_J'])<2e-19
d=max(abs(float(i['star_w'])-float(j['Wend_m'])) for i in xs for j in ref if i['pair']==j['pair'] and i['side']==j['side'] and i['method']==j['scheme'] and i['model']=='base')
print('max baseline width diff vs S27 [m]',d)
assert d<3e-12
a=mp.mpf; r=a('1.9')/mp.sqrt(6)
def clock(w):
 s=w/r
 return -1/(r/a('1021.7582426484306')*(-3-r*w/(a('2.44')*a('1.9')**2)+mp.sqrt(r/a('6.2'))/2*(s/(s*s+a('.0001'))+s/(s*s+a('.0112'))-a('.000225')/s**3)))
print('12 to 1 mm, no memory [s]',mp.quad(clock,[a('.001'),a('.012')]))
worst=0
for z in gs:
 def branch(side):
  return next(v for v in xs if all(v[k]==z[k] for k in ('pair','method','model')) and v['side']==side)
 H=branch('H');C=branch('C')
 val=mp.quad(clock,[a(H['end_w']),a(C['end_w'])])*10**6
 worst=max(worst,abs(val-a(z['late_gap_us'])))
 for k in ['check_star_ps','check_off_ps','check_event_ps']:assert abs(float(z[k]))<.1
 assert abs(float(z['late_gap_us'])-float(z['early_gap_us'])-float(z['change_ns'])/1000)<1e-7
 assert abs(float(z['change_ns'])-sum(float(z['move_'+k+'_ns']) for k in 'ROJ'))<1e-8
 if z['model']=='base':assert abs(float(z['change_ns']))<1e-9
 else: assert (float(z['change_ns'])<0)==(z['model']=='R')
print('quadrature plus CSV rounding error [us]',worst);assert worst<1e-7
for k in ['check_star_ps','check_off_ps','check_event_ps','late_gap_us','change_ns','tail_diff_ns']:
 def error(v,u,p):
  return max(abs(float(x[k])-float(y[k])) for x in gs for y in gs if x['method']==v and y['method']==u and x['model']==y['model'] and x['pair']==y['pair']==p)
 print(k,'maxabs',max(abs(float(x[k])) for x in gs))
 for p in ('B','S22'):
  print(p,'FV64 vs FT64, FV64 vs FV128, FD96 vs FV128',*[error(v,u,p) for v,u in [('FV64','FT64'),('FV64','FV128'),('FV128','FD96')]])
  if k=='change_ns':assert error('FV64','FT64',p)<.0001 and error('FV128','FD96',p)<(0.06 if p=='B' else 2)
print('PASS')

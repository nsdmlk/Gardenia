"""Checks and a rational certificate for finite tables. No PDE enclosure."""
from fractions import Fraction as Q
from math import factorial,isfinite
from scipy.special import ndtr
import csv
def tab(file,count):
 with open(file+'.csv') as f: r=list(csv.DictReader(f))
 assert len(r)==count
 for z in r:
  assert None not in z and None not in z.values()
  for k,v in z.items():
   if k not in ('law','trace','pair','method','source','case') and v:assert isfinite(float(v))
 return r
def atan(x,n):return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n+1))
lo=16*atan(Q(1,5),15)-4*atan(Q(1,239),6)
hi=16*atan(Q(1,5),16)-4*atan(Q(1,239),7)
def integral(t,n):
 # Alternating convergent Taylor series for integral of exp(-u^2/2)
 assert 0<t<2
 return sum((-1)**k*t**(2*k+1)/(2**k*factorial(k)*(2*k+1)) for k in range(n+1))
a,b=Q('0.94018413'),Q('0.94018414')
assert integral((a-Q('.20'))/Q('.45'),22)**2 < 2*lo*Q('.45')**2
assert integral((b-Q('.20'))/Q('.45'),21)**2 > 2*hi*Q('.45')**2
print('5% critical gap strictly in',float(a),float(b))
M=tab('moving',104); E=tab('early',72);T=tab('timing',36);R=tab('s01ref',48);F=tab('fem',12)
for r in T:
 for label,k in [('shared_clock','power_shared'),('cooling_only','power_cool')]:
  ref=next(t for t in R if t['source']==r['trace'] and t['case']==label and t['modes']==r['n'] and float(t['beam_mm'])>19)
  if r['law']=='G8' or k=='power_cool':assert abs(float(ref['power_at_05'])-float(r[k]))<1e-10
assert max(float(x['max_eval']) for x in M+E)<.07
def compare(rows,k1,k2,group,cols):
 x={tuple(r[u] for u in group):r for r in rows if k1(r)}
 y={tuple(r[u] for u in group):r for r in rows if k2(r)}
 assert x and x.keys()<=y.keys()
 print('pairs',len(x))
 for c,eps in cols.items():
  d=max(abs(float(x[i][c])-float(y[i][c])) for i in x)
  print(c,d)
  assert d<eps
compare(T,lambda x:x['n']=='96',lambda x:x['n']=='48',['trace','law'],dict(heat_pp=.0001,cool_pp=.0001))
for n in ['36','128','512']:
 compare(E,lambda x:x['n']=='72',lambda x:x['n']==n,['pair','law'],{k:.0011 for k in ('nm_0.1','nm_1','nm_5')})
for n,met in [('48','FV'),('96','FV'),('96','FD')]:
 compare(M,lambda x:x['n']=='192',lambda x:x['n']==n and x['method']==met,['law','R'],dict(gap_nm=.008,dt_ms=.003,gap_pp=.00005))
for x in M:
 if x['law']=='constant':
  assert abs(float(x['dt_ms']))<.0001 and abs(float(x['c100_end_nm'])-float(x['h100_end_nm']))<.0001
 if x['R']=='1000':assert float(x['gap_nm'])<0
 if x['R']=='100' and x['law'] in ['linear','exp','G8','sat']:
  assert float(x['c101_end_nm'])>0 and (float(x['h99_end_nm'])>0)==(x['law']=='sat')
for x in E:
 if x['law']=='constant':assert abs(float(x['nm_1']))<1e-5
 if x['law']=='G8' and x['n']=='72':assert abs(float(x['nm_1'])+({'S02':2.610307,'S03':28.640448}[x['pair']]))<1e-5
print('method, n, gap in pp for G8 / linear / exp / sat / pooled linear-exp, pooled risk %')
for met,n in [('FV',48),('FV',96),('FV',192),('FD',96),('FE',48),('FE',96),('FE',192)]:
 fe=met=='FE'
 data={x['law']:x for x in (F if fe else M) if int(x['n'])==n and (fe or (x['R']=='100' and x['method']==met))}
 def gap(*names):
  def values(k):return [Q(data[i][k+p+('' if fe else '_pp')]) for i in names for p in ('99','100','101')]
  return min(values('h'))-max(values('c'))
 orig,l,e,s=[gap(i) for i in ('G8','linear','exp','sat')]
 g=gap('linear','exp')
 assert s<g<orig<a<b<l<e and l-b>Q('.00018') and a-g>Q('.005')
 print(met,n,*map(float,[orig,l,e,s,g]),100*ndtr((.20-float(g))/.45))
print('PASS')


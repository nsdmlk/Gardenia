from pathlib import Path
from itertools import product
import csv,sys
from scipy.integrate import quad
from scipy.optimize import brentq
sys.path.insert(0,'../S25')
from sim import f
def read(p):return list(csv.DictReader(open(p)))
rows=read('endpoints.csv')
assert len(rows)==204
z=.012
def I(a,b):return quad(lambda w:-1/f(w),a,b,epsabs=1e-14)[0]
output=[]
for pair in ['B','S22']:
 for scheme in ('FV64','FV128','FD96'):
  lookup={(r['side'],int(r['x_nm']),int(r['y_ppm'])):r for r in rows if r['pair']==pair and r['scheme']==scheme}
  if not lookup:continue
  assert len(lookup)==34
  def delta(x,y):
   c,h=lookup['C',*x],lookup['H',*y]
   v=I(float(h['Wend_m']),float(c['Wend_m']))
   for key in ['T1_s','T12_s']:assert abs(v-(float(c[key])-float(h[key])))<1e-10
   return v*1e6
  D=delta((0,0),(0,0))
  if scheme=='FV64':
   ref=next(r for r in read('../S26/crossings.csv') if r['pair']==pair and r['x_um']=='2000')
   assert abs(D-float(ref['delta_us']))<1e-5
  for b,p in [(3,1),(400,100)]:
   G=list(product((-b,0,b),(-p,0,p)))
   common=[delta(g,g) for g in G]
   def diff(S):
    vals=[(delta(g,h),g,h) for g in S for h in S]
    return min(vals)
   w=diff([g for g in G if g[1]==0])[0];u=diff([g for g in G if g[0]==0])[0]
   both,c,h=diff(G)
   assert c==(-b,p) and h==(b,-p)
   assert min(common)>0
   if (pair=='B' and b==3) or (pair=='S22' and b==400):assert w>0 and u>0 and both<0
   output.append(dict(pair=pair,scheme=scheme,x_nm=b,y_ppm=p,nominal_us=D,common_min_us=min(common),common_max_us=max(common),width_min_us=w,power_min_us=u,both_min_us=both,nonadditivity_us=both-(w+u-D)))
   print(pair,scheme,b,p,*['%.6f'%v for v in list(output[-1].values())[4:]])
assert len(output)==12
with open('margins.csv','w',newline='') as f0:
 wr=csv.DictWriter(f0,fieldnames=output[0]);wr.writeheader();wr.writerows(output)
print('PASS')

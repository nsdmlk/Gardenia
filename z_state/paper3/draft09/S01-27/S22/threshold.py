"""Run after extra.py. Deterministic threshold for six means per rise."""
import csv, math
from statistics import NormalDist
N=NormalDist()
with open('extra.csv') as f:rows=list(csv.DictReader(f))
assert len(rows)==36
bias=.10
sigma=.225
required=2*bias+2*sigma*N.inv_cdf(.95)
print('needed',required)
for T in (100,300,1000):
 for method in ('FV','FD'):
  r=[z for z in rows if float(z['fall'])==float(z['R'])==T and z['method']==method]
  assert sorted(float(z['scale']) for z in r)==[.99,1.,1.01]
  off=float(r[0]['off_nm'])
  for z in r:
   assert float(z['off_nm'])==off and int(z['N'])==96
   assert abs((float(z['cold_nm'])+float(z['hot_nm']))/2-off)<1.e-8
  c=max(float(z['cold_pp']) for z in r)
  h=min(float(z['hot_pp']) for z in r)
  t=(c+h)/2
  e1=N.cdf((c+bias-t)/sigma)
  e2=N.cdf((t-h+bias)/sigma)
  risk=N.cdf((2*bias-(h-c))/(2*sigma))
  assert max(abs(risk-e1),abs(risk-e2))<1e-12
  limit=(h-c-2*bias)/(2*N.inv_cdf(.95))
  assert 0<limit<sigma and risk>.05
  print(T,method,'W0-U nm',off,'cold',c,'hot',h,'gap',h-c,'threshold',t,'risk %',100*risk,'critical sigma',limit)
  if T==100 and method=='FV':
   assert abs(h-c-.93825264)<.000001 and .050443<risk<.050446
print('PASS')

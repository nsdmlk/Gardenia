import math as m, csv
from scipy.special import ndtr,ndtri
from math import exp,pi,sqrt
def table(path):
 with open(path) as h:
  r=csv.reader(h)
  assert next(r)=='R off_nm method mesh tight max_lit_step_us cold_s hot_s diff_ms percentage'.split()
  return list(r)
x=table('time.csv')
ref=table('time_reference.csv')
assert len(x)==len(ref)==28
for a,b in zip(x,ref):
 assert len(a)==len(b)==10 and a[:6]==b[:6]
 for j,tol in enumerate((1e-6,1e-6,1e-4,1e-5),6):
  c,d=float(a[j]),float(b[j])
  assert m.isfinite(c) and m.isfinite(d) and abs(c-d)<tol
for i in range(0,28,7):
 for j in [6,7]:
  assert abs(float(x[i][j])-float(x[i+1][j]))<1e-8
  assert abs(float(x[i+2][j])-float(x[i+3][j]))<12e-6
 assert abs(float(x[i+2][8])-float(x[i+3][8]))<.001
 print(x[i+2])
assert .001*(2+81*exp(.08)+625*exp(.24))<.885
assert 8*(exp(.4)-1)*.05*(pi/2)**2*1.154<.57
assert .009*exp(pi*pi*.1*1e-5/.0165071925**2)*pi/.0165071925<1.8
F=1-exp(-1);Z=.016539;d=.03
P=.095*4.365363490834583*1e-5*(F+.03)/(d*sqrt(pi))
assert Z*(F+.03)/d/sqrt(pi)<.207 and .05*3*.095*1e-5*.207/F<.047e-6
for a,b in [(2*.0072/pi,.40343),(4*(.0072+3*P)*exp(-.00599*pi*pi*.4/Z**2)/pi,.00470)]:
 val=95/(d*sqrt(pi))*(F*.176e-6+2.944*Z*(a+P))
 print('probe upper',val);assert val<b
assert .875*.40343+1.125*.00470<.359
assert m.ceil((2*ndtri(.95)/.506)**2)==43
assert ndtr(ndtri(.95)+.05665-3.4238)<.0426
assert ndtr(-.382/.23)<.0484 and ndtr(-.377/.225)<.05
assert .9383<.2+.45*ndtri(.95)
print('PASS')

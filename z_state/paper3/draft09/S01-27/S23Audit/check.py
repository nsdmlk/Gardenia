"""Separate audit of finite sample means. No S23 solver imports."""
import csv
import mpmath as mp
mp.mp.dps=56
M=mp.mpf
def read(path):
 with open(path) as f:return list(csv.DictReader(f))
mv,fe=map(read,('moving.csv','fem.csv'))
assert len(mv)==104 and len(fe)==12
b,s=M('.1'),M('.225')
crit=2*b+2*s*mp.sqrt(2)*mp.erfinv(M('.9'))
print('critical gap',crit)
for k,n in [('FV',48),('FV',96),('FV',192),('FD',96),('FE',48),('FE',96),('FE',192)]:
 data=[z for z in (fe if k=='FE' else mv) if int(z['n'])==n and (k=='FE' or (z['method']==k and z['R']=='100'))]
 for labels in [('G8',),('linear',),('exp',),('linear','exp')]:
  rows=[z for z in data if z['law'] in labels]
  assert len(rows)==len(labels)
  def col(l):
   return [M(z[l+p+('' if k=='FE' else '_pp')]) for z in rows for p in ['99','100','101']]
  c,h=max(col('c')),min(col('h'))
  d=h-c
  assert d>2*b and (d>=crit)==(labels in [('linear',),('exp',)])
  t=(c+h)/2
  def density(x,mu):return mp.exp(-((x-mu)/s)**2/2)/(s*mp.sqrt(2*mp.pi))
  l=mp.quad(lambda x:density(x,h-b),[-mp.inf,t])
  r=mp.quad(lambda x:density(x,c+b),[t,mp.inf])
  assert max(abs(l-r),abs(l-mp.ncdf((2*b-d)/(2*s))))<M('1e-40')
  print(k,n,'+'.join(labels),*[mp.nstr(x,14) for x in (d,t,100*l)])
# Check self-similar sign on a mixed eigenmode near x=1.
K=M('.7'); S=M('1'); freq=mp.pi/2
def w(y,t):
 rho=mp.exp(-t)
 return mp.cos(freq*(1+mp.sqrt(rho)*y))*mp.exp(-K*freq**2*(S-rho))
for t in [1,3,6]:
 for x in [-3,-1,2]:
  y=M(x)
  res=mp.diff(lambda z:w(y,z),t)-K*mp.diff(lambda z:w(z,t),y,2)+y/2*mp.diff(lambda z:w(z,t),y)
  assert abs(res)<M('1e-40')
# Explicit finite-rank approximation to the angle argument is not a proof.
print('PASS')

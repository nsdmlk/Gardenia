"""S30 scalar enclosures. SI, exact decimal inputs, outward interval checks."""
from ivmodel import *
import csv
B=1-I.exp(-D(1))
assert D('.63212')<B<D('.632121')
lo=D('.015');hi=D('.0186');p=D('1.98');T=D('.0501')
a0=hi/2
E=D(['.002063','.002064'])
assert f(D('.01650698516'))<0<f(D('.01650698517'))
W=D(['.01850698516','.01850698517'])
assert E.a<(W-D('.002'))/8<E.b
for i in range(1760):
 w=D('.001')+D([i,i+1])*D('.00001')
 assert fp(w)>0 and K(w)>0
assert f(lo)>D('-.0008') and f(hi)<D('.0006')
assert K(hi)>D('.040') and K(lo)<D('.049')
assert kb*(D('.102')/d/lo**2+D('.021')/d**3)<3
assert D('.07')-D('.042')*hi/d>0
assert W+D('.0006')*T<hi
assert 3*D('.0006')/D('.04')<D('.05')
# Gaussian and upper gain
def mass(w):
 u=(w/(2*d))**2
 return w/(d*I.sqrt(pi))*(1-u/3+u*u/10)
assert p*mass(hi)/B<D('1.7')
for j in range(36):
 w=lo+j*D('.0001')
 assert K(w)*mass(w+D('.0001'))/B<D('.0332')
assert D('.049')*D('1.7')+D('.0008')+D('.000667')<D('.09')
print('Mass bound, input, speed',small(mass(hi)),small(p*mass(hi)/B),small(D('.049')*D('1.7')+D('.0008')+D('.000667')))
# Initial positivity, moments and edge slopes. Literal normalized profiles
def check(tag,v):
 a=sum(abs(t)*(2*j+1) for j,t in enumerate(v) if j)
 assert v[0]>a
 peak=sum(abs(t) for t in v)
 slope=(a+v[0])*pi/W
 assert peak<D('.02') and slope<4
 mean=sum(t*((-1)**j)*2/((2*j+1)*pi) for j,t in enumerate(v))
 sq=sum(t*t for t in v)/2
 assert mean>0 and D('1.5')*mean+D('.375')*sq<D('.031')
 print(tag,'peak_up,slope_up,mean,rms,Mrange',*[small(v) for v in (peak,slope,mean,I.sqrt(sq),D('1.5')*mean+D([0,'.375'])*sq)])
check('S22 H',[D('1.799')*W/k**2*I.exp(-D('.000004')*k**2/W**2) for k in [(j+D('.5'))*pi for j in range(48)]])
check('S22 C',[D('.00002')])
rows=[z for z in csv.DictReader(open('initial.csv')) if z['off']=='2000']
assert sorted(t['sign'] for t in rows)==['-1','1']
for row in rows:
 check('B '+row['sign'],[D(row['m'+str(j)]) for j in range(80)])
 for key in ['j','J']:assert 0<D(row[key])<D('.03')
# H and reaction
u=(a0/d)**2;assert u<D('.24')
hmax=5*a0**2+30*(a0*E-E**2/2)
assert hmax<D('.000945')
assert 263*hmax<D('.25') and (1+D('.25'))**D('1.5')<2
assert 263*40*(lo/2-E)*(1-u/3)>4
assert 263*40*(lo/2-E)*(1-u/3)*E>D('.02')
source=q*p/(d*I.sqrt(pi));assert source<257 and B*source>161
assert D('.045')*40*a0<D('.017')
assert 263*(1-D('.017')/D('.76'))>257
assert 155*(1+D('.017')/D('.76'))<161
assert 155*780*hmax/D('.76')<161
for ms,c in [(1,80),(2,120),(4,145)]:assert 155*(1-I.exp(-D(780)*ms/1000))>c
print('Hmax, source',small(hmax),small(source))
# Integral accounting
mu=1/D(15200)+1/D(88400)
assert mu<D('.000078') and I.log(D(2))<D('.694')
lower=W-(D('.0008')+D('.000667')+3*D('.09')*D('1.7')*mu)*T-D('.049')*D('.03')*mu-D('.0332')*D('.099')
assert lower>D('.01514')
p0=D('.0499')
budget=D('.020')*D('.001')+D('.022')*D('.001')+D('.023')*D('.002')+D('.024')*D('.0459')
upper=W+D('.0006')*T-p*(budget-D('.024')*(1+I.log(D(2))+D('.05')*p0)*mu)
print('mu,budget,lower,upper',small(mu),small(budget),small(lower),small(upper))
assert upper<D('.01619')
print('PASS')

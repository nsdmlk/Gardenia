"""Interval checks of scalar constants. No enclosure of driven nonlinear PDE."""
from ivmodel import *
import csv
for i in range(1800):
 w=D('.001')+D([i,i+1])*D('.00001')
 assert fp(w)>0 and K(w)>0
assert f(D('.019'))<D('.002')
assert f(D('.01650698516'))<0 and f(D('.01650698517'))>0
assert -f(D('.0162'))>D('.00012') and -f(D('.012'))<D('.00414')
assert K(D('.001'))<D('.54') and K(D('.012'))<D('.058')
w=D(['.01850698516','.01850698517'])
assert w+D('.002')*D('.0501')<D('.019')
def check(v):
 assert sum(abs(a)*(2*j+1) for j,a in enumerate(v) if j)>0
 assert sum(abs(a)*(2*j+1) for j,a in enumerate(v) if j)<v[0]
 assert sum(abs(a) for a in v)<D('.02')
check([D('1.799')*w/k**2*I.exp(-D('.000004')*k**2/w**2) for k in [(j+D('.5'))*pi for j in range(48)]])
rows=[z for z in csv.DictReader(open('initial.csv')) if z['off']=='2000']
assert len(rows)==2
for z in rows:
 check([D(z['m'+str(j)]) for j in range(80)])
 for v in ['j','J']:assert 0<D(z[v])<1
print('width law and initial condition brackets PASS')
assert D('1.98')/(1-I.exp(-D(1)))<4
assert 4+4*D(88400)/73200<9
assert pi**2*D('.025')/D('.019')**2>683
assert pi**2*D('.025')/D('.0162')**2>940
assert q*D('1.98')/(d*I.sqrt(pi))<257
assert D(257)/683<D('.38')
r=D('.38')*I.sqrt(D(19))
assert D('1.5')*r+D('.375')*r*r<D('3.52')
z=D('.001')/D('1.5')
assert (D('.003')-D('.058')*9/15200-z*D('3.52')/940)/D('.00414')>D('.70')
def defect(t):
 return [2*D('3.52')*I.exp(-940*t)/940,2*D('3.52')*z/D('.00012')*I.exp(-940*t)/940,2*D('.54')/D('.00012')*9*I.exp(-15200*t)/15200]
for dt,cap in [('.003','.003'),('.033','1.7e-15'),('.70','1e-280')]:
 a=defect(D(dt))
 print('time after cutoff s',dt,'R O J bounds s',*[str(v.b) for v in a])
 assert sum(a)<D(cap)
assert defect(D('.003'))[2]<D('9e-20')
print('PASS')

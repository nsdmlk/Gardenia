"""Scalar checks only. No interval PDE claim."""
from ivmodel import *
import csv
from sim import f as raw,coef,r
from scipy.optimize import brentq
# Monotonic to 19 mm for all eta, sign at .001 and .019. Confirm upper stable root is far.
for i in range(1800):
 x=D('.001')+iv(i,i+1)*D('.00001')
 assert fp(x)>0
for i in range(100):
 assert fp(D('.05')+iv(i,i+1)*D('.0002'))<0
for i in range(310):
 assert f(D('.019')+iv(i,i+1)*D('.0001'))>h*D('.01')*3/rs
loose=iv('-.01','.01')
assert f(D('.001'))+h*D('.01')*3/rs<0 and f(D('.07'))+h*D('.01')*3/rs<0
for value in [-.01,-.001,0,.001,.01]:
 fun=lambda w:f(w)-D(str(value))*3*h/rs
 fun0=lambda w:raw(w)-value*coef*3/r
 for a0,b0 in [(.015,.019),(.05,.07)]:
  z=brentq(fun0,a0,b0,xtol=1e-16)
  err=D('1e-13')
  x=D(str(z))
  assert fun(x-err)*fun(x+err)<0
  print('eta',value,'root_m',z,'+/- 1e-13')
# gradient in B via reflection heat kernel + rearrangement of nonnegative pulse envelope
R=I.exp((D('.01851')/(2*d))**2)
Q=q/D('.01650')*R
G=2*Q*D('.05')*I.sqrt(D('1.525')*D('.000503')/(pi*D('.1')))
print('B physical gradient upper',G)
assert G<D('1.8')
# verify that all projected S24 coefficients are small enough in finite expansion
with open('initial.csv') as s:
 for a0 in csv.DictReader(s):
  w=D('.01650698')+D(a0['off'])*D('1e-6')
  assert D(a0['m0'])>sum((2*i+1)*abs(D(a0['m'+str(i)])) for i in range(1,80))
  alpha=D(a0['alpha']); a,b=[I.exp(-D(str(k))*D('.00025')) for k in (15200,88400)]
  P=[-a*b*alpha,a*b+(a+b)*alpha,-a-b-alpha,D(1)]
  for sign in [1,-1]:
   levels=[1+sign*t/2 for t in P]
   assert all(0<t and t<D('1.525') for t in levels)
   assert sum(levels)*D('.000125')<D('.000503')
  assert pi/w*sum((2*i+1)*abs(D(a0['m'+str(i)])) for i in range(80))<D('1.8')
print('PASS')

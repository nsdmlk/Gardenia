"""Gardenia 14 (geometry and moments from 13). Run with python3, mpmath, assertions enabled."""
from mpmath import iv as I
from math import comb,factorial
from itertools import product
from functools import lru_cache
I.dps=50
D=I.mpf;E=I.exp;pi=I.pi;sq=I.sqrt
def v(a,b):return D([str(a),str(b)])
def hull(l,h):return D([l.a,h.b])
F=1-E(-D(1))
def erf(x):
    assert 0<=x<1
    term=x; total=x
    for j in range(1,22):
        term=-term*x*x/j
        total+=term/(2*j+1)
    return 2/sq(pi)*(total+v(0,1)*(-term*x*x/22)/45)
def B(W,d,b):
    def calc(w):return (erf((w*500+b)/d)+erf((w*500-b)/d))/2
    return hull(calc(W.a),calc(W.b))
rs=D('1.9')/sq(6);h=rs*rs/D('1021.7582426484306')
coef=h*16/pi*4*pi*D('1e-7')*pi**D('1.5')*110200/(rs*D('5.51')/(D('1.5')*D('6.2')))
def K(w,d):
    return coef*(D('.102')/w+D('.07')/d-D('.021')*w/d**2)
a=(rs/100)**2;b=28*(rs/50)**2
def fp(w):
    return h*(-1/(D('2.44')*D('1.9')**2)+sq(rs/D('6.2'))/2*((a-w**2)/(w**2+a)**2+(b-w**2)/(w**2+b)**2+3*(D('.015')*rs)**2/w**4))
U=v('.01650698516','.01650698517')
W=v('.01650698516','.016539')
assert D('.35')<fp(W)<D('.41')
L=D('.00001');A=D('.00002');P=v('.09025','.09975');p=D('.09025');pmax=D('.09975')
T=[D(0),D('.0014'),D('.048')];r=D(7)/240
q=D('4.365363490834583')
assert A+3*L*pmax*q/(D('.016')*sq(pi))<D('.0005')
assert 8*E(D('.004'))*E(-E(D('.004')))>D('2.943')
assert 8/E(D(1))<D('2.944')
Fplus=F+D('.0015')
assert D('1.21')*E(-15200*D('.00139'))<D('1e-8')
assert 15200*88400*L**2/2<D('.068')
assert 30*(E(D('.41')*D('.04801'))-1)<D('.60')
assert 3*D('.05')*L*pmax*D('.536')*Fplus/F*10**6<D('.085')
def moments(n):
    k=pi*(n+D('.5'));s=(-1)**n/k
    m=[s]
    for j in range(2,29,2):m.append(s-j*(j-1)*m[-1]/(k*k))
    return m

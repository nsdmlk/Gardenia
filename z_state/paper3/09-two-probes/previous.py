"""Interval checks for the inequalities in the note. SI units. Run without -O."""
from mpmath import iv as I
from math import factorial
I.dps=45
D=I.mpf
def iv(a,b): return D([str(a),str(b)])
def small(x):return (float(x.a),float(x.b))
pi=I.pi
w0=D('.017');d=D('.01904'); chi=D('.1');q=D('4.365363490834583')
a=D('1.9');rs=a/I.sqrt(6); tau=D('1021.7582426484306'); R=D('6.2')
bf=rs*D('5.51')/(D('1.5')*R)
h=rs**2/tau
kb=h*16/pi*4*pi*D('1e-7')*(pi**D('1.5')*rs*d*110200)/(rs*bf)
b1=(D('.01')*rs)**2;b2=28*(D('.02')*rs)**2;b3=(D('.015')*rs)**2
boot=I.sqrt(rs/R)/2
def f(w):
    return h*(-3/rs-w/(D('2.44')*a**2)+boot*(w/(w*w+b1)+w/(w*w+b2)-b3/w**3))
def fp(w):
    return h*(-1/(D('2.44')*a**2)+boot*((b1-w*w)/(w*w+b1)**2+(b2-w*w)/(w*w+b2)**2+3*b3/w**4))
def K(w): # w<2d only
    return kb*(D('.102')/d/w+D('.07')/d**2-D('.021')*w/d**3)
def slope(w):
    kp=kb*(-D('.102')/d/w**2-D('.021')/d**3)
    return fp(w)-f(w)*kp/K(w)
def cells(i,j,step=10): # micrometres
    for m in range(i,j,step):yield I.mpf([m,min(m+step,j)])/1000000
assert f(D('.01650698516'))<0<f(D('.01650698517'))
assert f(D('.05837333820'))>0>f(D('.05837333821'))
for u in cells(1000,16500,50):assert fp(u)>0
for u in cells(16500,17001,1):
    assert slope(u)>D('.33') and K(u)>D('.043')
for u in cells(17000,30000,5):
    assert slope(u)<D('.334') and 0<K(u)<D('.044')
for u in cells(17001,17100,5):assert slope(u)>0
assert f(D('.017001'))/K(D('.017001'))>D('.00398108')
for u in cells(17100,30000,5):assert f(u)/K(u)>D('.00398108')
for u in cells(30000,59000,20):assert fp(u)<0
assert f(D('.030'))>0
assert K(D('.0165'))<D('.045')
print('Free roots, signs and slopes OK')
p=iv('.008424737','.008424740')
F0=1-I.exp(-1); F1=8/I.exp(1)
b0=w0/d/I.sqrt(pi); e=(w0/(2*d))**2
kap=4*chi/w0**2; lam=kap*pi**2/4
c=p*q/(kap*w0)
assert c*b0/2<D('.0004')
assert c*b0/2*(F0+3*D('.0004'))<D('.00026')
assert 3415<lam<3416
assert D('.009')*pi/w0*I.exp(lam*D('.00001'))<D('1.8')
assert D('.00002')*lam<p*q/w0*b0*I.exp(-e)*F0
assert b0*(2/pi-e*(2/pi-16/pi**3))>D('.29')
assert 8*I.exp(D('.08'))*I.exp(-I.exp(D('.08')))>D('2.9')
# Polynomials stored by powers of x^2
def prod(A,B):
    C=[D(0)]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        for j,y in enumerate(B):C[i+j]+=x*y
    return C
def G(A):
    V=[v/((2*i+1)*(2*i+2)) for i,v in enumerate(A)]
    return [sum(V)]+[-v for v in V]
def lin(A):return [F0+F1*A[0]]+[F1*r for r in A[1:]]
B=[b0*(-e)**i/factorial(i) for i in range(11)]
eps=b0*e**11/factorial(11)
assert eps<D('1e-14')
H1=G([c*F0*b for b in B])
H2=G([c*z for z in prod(B,lin(H1))])
J=p/F0*sum(z/(2*i+1) for i,z in enumerate(prod(B,lin(H2))))
# |F'''| <= 2500 on [0,.0004]. Error of linearization and two Picard steps
rem=2500*D('.0004')**3/6
err1=c/2*(b0*3*D('.0004')+eps)
err2=c/2*(b0*(3*err1+rem)+2*eps)
errJ=p/F0*(b0*(3*err2+rem)+2*eps)
assert errJ<D('2e-10')
J+=iv('-2e-10','2e-10')
g0=f(w0)/K(w0);alpha=(J-g0)/J
print('J',small(J),'alpha',small(alpha),'stationary error',small(errJ))
assert D('.00398')<J<D('.00398108') and J/p<D('.473')
assert D('.00002455')<alpha<D('.0000251')
us=D('1e-6')
ns=15200;nf=88400
delay=1/D(ns)+1/D(nf)
def tail(t):return nf/(D(nf)-ns)*I.exp(-ns*t)
T=D('.003')
assert D('77.10')*us<delay<D('77.102')*us
assert tail(T)<D('1e-18')
assert (delay-tail(T)/ns-alpha*T)>77*us
assert delay+3*D('.00052')/(F0*(lam-400))<78*us
assert p*q/w0*b0*3<400
excess=D('2.9')*D('.0084')*D('.29')/D('.473')*(1-I.exp(-lam*D('.002')))/lam*(1-tail(D('.001')))
assert excess>D('4.34')*us
assert delay*I.exp(D('.334')*T)-excess<D('72.9')*us
assert D('.334')*D('73.5')*us<alpha-D('1e-18')
assert D('.33')*D('76.2')*us>alpha
assert J*D('76.2')*us*D('.044')<D('1e-7')
assert J*(D('73.5')+D('4.5')*I.exp(D('.334')*48))*us*D('.044')<D('.008')
assert J*us*(D('.6')*I.exp(D('.33')*(48-T))-D('73.5'))*D('.043')>D('.0005')
assert f(iv('.025','.026'))<D('.002')
print('Thermal response and exit inequalities OK',small(excess/us))

# 100 us pulse. Roots bracketed above. Temperature is only evolved while driven.
w=iv('.0165071925','.0165071933');tp=D('.0001');tm=D('.001')
yy=w/(2*d);bb=w/(d*I.sqrt(pi))
beta=bb*sum((-yy**2)**i/(factorial(i)*(2*i+1)) for i in range(11))+iv('-1e-14','1e-14')
assert bb*(2/pi-yy**2*(2/pi-16/pi**3))>D('.28')
lam2=pi**2*chi/w**2
assert D('.009')*pi/w*I.exp(lam2*D('.00001'))<D('1.8')
u=iv('.01650698516','.016508')
assert D('.04478')<K(u)<D('.044784')
assert D('.38')<fp(u)<D('.39')
assert D('.009')+D('.102')*q*tp/(d*I.sqrt(pi))<D('.011')
assert 8*I.exp(D('.088'))*I.exp(-I.exp(D('.088')))>D('2.9')
# bounds on the total decrement due to current, in nm, while W is in the box
def hi(p,y):
    return D('1e9')*D('.044784')*p*tp*beta*(1+3*(y+p*q*tp/(2*d*I.sqrt(pi)))/F0)
def lo(p,y):
    return D('1e9')*D('.04478')*p*tp*(beta+D('2.9')*y*D('.28')*(1-I.exp(-lam2*tp))/(lam2*tp*F0))*(1-tail(tm-tp))
print('Pulse bounds nm',small(hi(D('.1002'),D('.00002'))),small(lo(D('.0990'),D('.009'))))
assert hi(D('.1002'),D('.00002'))<D('207.15')
assert lo(D('.0990'),D('.009'))>D('208.29')
assert hi(D('.095'),D('.009'))<D('207.3')
assert lo(D('.102'),0)>D('208.29')
assert (w-D('.01650698516'))*I.exp(D('.39')*D('.002'))<D('209e-9')
assert D('.39')*D('209e-9')*tm<D('.082e-9')
assert D('.102')*beta/F0*tail(D('.0019'))<D('1e-12')
print('Pulse and opposite counterexamples OK')

assert (w-D('.01650698517'))>D('207.32e-9')
assert (w-D('.01650698516'))<=D('208.15e-9')
assert D('.38')*D('.02e-9')>D('.044784')*D('1e-12')
assert f(D('.03808'))/K(D('.03808'))>D('.027')
assert f(D('.03808'))/(kb/D('.03808')**2*(D('.28')+D('.06')*I.exp(D('-.5'))))>D('.027')
assert f(iv('.025','.026'))<D('.002')
assert f(D('.1'))<0

# Strong version, suppression before shutoff
assert excess/F0>D('6.9')*us
assert delay*I.exp(D('.334')*T)-excess/F0<D('70.4')*us
cross=T+I.log((D('.0005')/D('.043')/J/us+D('73.5'))/D('3.1'))/D('.33')
assert cross<D('41.8')
remain=D(0)
for i in range(1010,16501,10):
    v=D(i)/1000000
    speed=K(v)*J*(1-tail(T))-f(v)
    assert speed>0
    remain+=D('1e-5')/speed
assert remain<D('5.7')
print('Time bounds, s',small(cross),small(remain))

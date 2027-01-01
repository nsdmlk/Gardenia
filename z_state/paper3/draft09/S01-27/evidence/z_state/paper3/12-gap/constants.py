"""Gardenia 11. Run with Python 3 and mpmath; assertions enabled. SI except mm and pp where indicated."""
from mpmath import iv as I
I.dps=40
D=I.mpf
pi=I.pi; E=I.exp; sq=I.sqrt
def v(a,b):return D([str(a),str(b)])
def show(name,*args):print(name,*(round(float(x),9) for x in args))
u=D('.01650698516');z=D('.016539');w=v('.01650698516','.016539')
F=1-E(-D(1));chi=D('.1');d0=D('.016')
def erf(x):
    assert 0<=x<1
    term=x; total=x
    for j in range(1,22):
        term=-term*x*x/j
        total+=term/(2*j+1)
    return 2/sq(pi)*(total+v(0,1)*(-term*x*x/22)/45)
def B(W,d,b):
    return (erf((W*500+b)/d)+erf((W*500-b)/d))/2
r=D('1.9')/sq(6);h=r*r/D('1021.7582426484306')
c=h*16/pi*4*pi*D('1e-7')*pi**D('1.5')*110200/(r*D('5.51')/(D('1.5')*D('6.2')))
for i in range(160,300):
    d=v(i,i+1)/10000
    K=c*(D('.102')/w+D('.07')/d-D('.021')*w/d**2)
    assert D('.039')<K<D('.05')
a=(r/100)**2;b=28*(r/50)**2
fp=h*(-1/(D('2.44')*D('1.9')**2)+sq(r/D('6.2'))/2*((a-w**2)/(w**2+a)**2+(b-w**2)/(w**2+b)**2+3*(D('.015')*r)**2/w**4))
assert D('.35')<fp<D('.41')
L=D('.00001');gap=D('.00199')
Q=D('4.365363490834583')/(sq(pi)*d0)
P=D('.09975');A=D('.009');cold=D('.00002')
bmax=B(z,D(16),D(0)); bmin=B(u,D(30),D(5))
assert bmax<D('.536') and bmin>D('.294')
motion=3*D('.05')*P*L*bmax/F*10**6
drift=30*(E(D('.41')*D('.01001'))-1)
show('motion, drift um',motion.b,drift.b)
assert motion+drift<D('.26')
assert 30*E(D('.41')*D('.052'))<31
assert E(-(D(5)/16)**2)>D('.90')
assert D('1.21')*E(-15200*D('.001'))<D('.000001')
assert D('1.21')*E(-15200*D('.002'))<D('1e-12')
act=D('.039')*D('1.805')*D('.9')*bmin*D('.002')*D('.999999')*10**6
show('actuation um',act.a)
assert act>37
k=chi*pi**2/z**2
R=(1-E(-chi*pi**2*L/u**2))/(chi*pi**2*L/u**2)
tail=(A+P*Q*L)*4/pi*E(-k*gap)/(1-E(-8*k*gap))
assert A+3*P*Q*L<D('.01')
assert 8*E(D('.08'))*E(-E(D('.08')))>D('2.93')
cold1=300*bmax*(cold+P*Q*L/2)
hot2=300*bmax*(tail+P*Q*L/2)
m=100*D('2.93')*A*R*2/pi
show('cold1, hot2 pp, residual temperature',cold1.b,hot2.b,tail.b)
# mm derivatives of overlap
assert 1/(16*sq(pi))<D('.036')
# tighter bounds from log derivative and cosh
assert bmax/16<D('.034')
# span normalized to 1; t in [0,1], step to middle r0
assert (z*500+5)/16<D('.83')
assert 2*5*bmax/16**2<D('.021')
assert tail+P*Q*L<A
assert m*bmin>D('.486')
for j in range(83):
    x=v(j,j+1)/100
    assert abs(2-10*x*x+4*x**4)<D('3.1')
    assert abs(6*x-4*x**3)<3
    assert abs(4*x*x-2)<D('2.01')
# Geometry + moving-width bound for 48 ms horizon (time in ms)
assert 3*D('.05')*P*L*bmax/F*10**6<D('.127')
assert 30*D('.00041')*E(D('.00041')*49)<D('.0126')
assert 100*F*D('1.05')*D('.036')*D('.001')*(D('.127')+D('.0126')*D('.01'))<D('.00031')
assert 100*F*D('1.05')*D('.036')*D('.001')*D('.0126')<D('.000031')
assert 100*F<D('63.22')
assert D('.95')*m*bmin>D('.4617')
assert D('1.05')*cold1<D('.0164')
assert D('1.05')*300*bmax*P*Q*L/2<D('.0131')
assert k/1000>D('3.6')
# Dirichlet heat flow on [0,Z/2] of constant 1: alternating centre series <=4/pi times first exponential.
assert D('1.05')*300*(A*z/(d0*sq(pi))*2/pi+bmax*P*Q*L*4/pi)<D('1.09')
assert D('1.05')*300*bmax*(cold+D('1.5')*P*Q*L)<D('.043')
assert D('1.05')*300*bmax*((cold+2*P*Q*L)*4/pi*E(-k*D('.00149'))+P*Q*L/2)<D('.0145')
# Adversarial family with static beam at 30 mm and 5 mm offset
d=D('.030')
lam=chi*pi**2/u**2
bh=B(z,D(30),D(5))
g=E(-(D(5)/30)**2)*(E(z*D('.005')/d**2)+E(-z*D('.005')/d**2))/2
a0=100*D('2.944')*A*z/(d*sq(pi))*2/pi*g*(1-E(-k*L))/(k*L)
assert 8/E(D(1))<D('2.944')
assert a0<D('.504') and lam/k-1<D('.004')
Wspan=2*(D('.127')+D('.0126')*D('48.01'))/1000
err=100*D('2.944')*bh*(cold+D('2.5')*P*Q*L*d0/d)+100*F*D('.036')*Wspan
show("first mode, remainder upper",a0.b,err.b)
assert err<D('.024')
# exp(-kt)-exp(-lam*t) <= (.004)/e < .002
up=D('.506');low=D('.486');e=D('.024')
for L1 in [D(1),D('.5')]:
    limit=D('.95')*(max(up-low,up*L1)+2*e)/4
    show('coefficient cap, obstruction',L1,limit.b)
    assert limit<(D('.132') if L1==1 else D('.072'))
print("OK")


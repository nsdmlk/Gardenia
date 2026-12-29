"""Gardenia 10. Run with Python 3 and mpmath; assertions enabled. SI except mm and pp where indicated."""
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
def test(t,dd,db,da,e,top=30):
    t,dd,db,da,e,top=map(lambda x:D(str(x)),[t,dd,db,da,e,top])
    q=1/(1-t); n=2*q
    grad=D('.034')*dd+D('.021')*db
    hess=D('.536')/256*(D('3.1')*dd**2+6*dd*db+D('2.01')*db**2)
    err=100*F*(t/2*(D('1.05')*hess+2*da*grad)+n*D('1.05')*D('.036')*D('.00026'))
    C=D('1.05')*(cold1+(q-1)*hot2)+err
    H=D('.95')*m*B(u,top,D(5))-D('1.05')*q*hot2-err
    show('r,d,b,a,e,top,err,Cobs,Hobs,emax',t.a,dd.a,db.a,da.a,e.a,top.a,err.b,(C+n*e).b,(H-n*e).a,((H-C)/(2*n)).a)
    return C+n*e,H-n*e
for row in [(.5,0,0,.10,.049),(.5,.2,.2,.01,.04),(.2,.2,.2,.01,.08),(.2,.4,.4,.01,.07),(.2,.5,.5,.02,.065),(.2,0,0,.10,.08),(.2,.2,.2,.01,.12,19.5),(.5,.1,.1,.004,.045),(.2,.25,.25,.01,.075)]:
    lo,hi=test(*row)
    threshold=D('.334') if len(row)>5 else D('.232')
    assert lo<threshold<hi
def base(d,b,hi=False):
    return 100*F*B(z if hi else u,D(str(d)),D(str(b)))
for t in ['.5','.2']:
    t=D(t); q=1/(1-t)
    high=q*(base(16,5,True)-base(16,5-10*t))+300*(A*z/(D('.016')*sq(pi))*2/pi+bmax*P*Q*L/2)+(q-1)*hot2
    low=base(16,0)-q*base(16+14*t,0,True)+(q-1)*base(30,0)-q*hot2
    show('counterexamples r,hot upper, cold lower',t.a,high.b,low.a)
    assert high<D('-1') and low>D('1.71')
    assert 300*bmax*(A+P*Q*L/2)+(q-1)*hot2+2*q*100*F*D('.036')*D('.00026')<D('1.51')
    assert q*hot2+2*q*100*F*D('.036')*D('.00026')<D('.04')
    # Noise-only obstruction modulo affine zero; same initial width, d=30, |delta|=5.
    bg=100*F*D('.036')*D('.00052')
    bh=B(z,D(30),D(5))
    h1=bg+300*(A*z/(D('.030')*sq(pi))*2/pi+bh*P*Q*L/2)
    h2=bg+300*bh*(tail+P*Q*L/2)
    upper=D('.95')*(h1+(2*q-1)*h2)/(4*q)
    show('indistinguishability noise (sufficient)',upper.b)
    assert upper<(D('.069') if q==2 else D('.107'))
print('OK')


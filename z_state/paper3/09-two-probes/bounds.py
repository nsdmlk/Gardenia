"""Gardenia 09. Run with Python 3 and mpmath; assertions enabled. SI except mm and pp where indicated."""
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
motion=2*D('.05')*P*L*bmax/F*10**6
drift=30*(E(D('.41')*D('.00201'))-1)
show('motion, drift um',motion.b,drift.b)
assert motion+drift<D('.12')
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
assert A+2*P*Q*L<D('.01')
assert 8*E(D('.08'))*E(-E(D('.08')))>D('2.93')
cold1=300*bmax*(cold+P*Q*L/2)
hot2=300*bmax*(tail+P*Q*L/2)
m=100*D('2.93')*A*R*2/pi
show('cold1, hot2 pp, residual temperature',cold1.b,hot2.b,tail.b)
# mm derivatives of overlap
assert 1/(16*sq(pi))<D('.036')
# tighter bounds from log derivative and cosh
assert bmax/16<D('.034')
assert 2*5*bmax/16**2<D('.021')
for top,dd,db,noise,cal,theta in [(19.5,0,0,.15,.01,.33),(24,0,0,.12,.01,.28),(30,0,0,.10,.01,.233),(30,.01,.02,.07,.02,.235)]:
    G=100*F*(D('.036')*D('.00012')+D('.034')*D(str(dd))+D('.021')*D(str(db)))
    C=cold1+G;H=m*B(u,D(str(top)),D(5))-hot2-G
    err=2*D(str(noise))+D(str(cal))
    lo=D('1.05')*C+err;hi=D('.95')*H-err
    show('dmax '+str(top)+' G,C,H,cold_max,hot_min,margin_noise',G.b,C.b,H.a,lo.b,hi.a,((D('.95')*H-D('1.05')*C-2*D(str(cal)))/4).a)
    assert lo<D(str(theta))<hi
# Strong counterexample by sequential intermediate value theorem
def base(d):return 100*F*B(u,D(str(d)),D(0))
def high(d,peak):return 100*(F+3*(peak+P*Q*L/2))*B(z,D(str(d)),D(0))
for d in [18,19,19.3]:
    show('d,low,highHot,highCold2',d,base(d).a,high(d,A).b,high(d,tail).b)
assert base(18)>high(19,A)
assert high(19.3,tail)<base(19)
assert high(19.3,cold)<base(19)

def band(b,h):
    return 100*F*B(u,D(19),D(str(b))),100*(F+3*(h+P*Q*L/2))*B(z,D(19),D(str(b)))
for b in [0,4.6,4.7,4.8,5]:
    show('offset low high hot cold2',b,band(b,A)[0].a,band(b,A)[1].b,band(b,tail)[1].b)

assert band(0,cold)[0]>band(4.6,A)[1]
assert band(5,max(cold,tail))[1]<band(4.6,A)[0]
# Second measurement of the target is also covered by upper hot envelope.
assert cold>tail
# ratio diagnostic at zero additive offset
assert cold1+D('.000274')<D('.001')*100*F*bmin
assert m*bmin-hot2-D('.000274')>D('.013')*(100*F*bmax+hot2)
# Same geometry d=30, offset=5, possible equal readouts under bounded noise and offsets
bh=B(z,D(30),D(5))
# For the same initial width the baseline changes by at most 0.24 um between runs.
baseDiff=100*F*D('.036')*D('.00024')
# hot initial cosine dominated by mode on Z, forcing by Q*P; integral of cosine = 2/pi
span1=baseDiff+300*(A*z/(D('.030')*sq(pi))*2/pi+bh*P*Q*L/2)
span2=baseDiff+300*bh*(tail+P*Q*L/2)
show('span1,span2, quarter sum',span1.b,span2.b,((span1+span2)/4).b)
assert span1+span2<D('.56')
assert 100*bmax*(F+3*(A+P*Q*L/2))<36
print('OK')


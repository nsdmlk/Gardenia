"""Upper bound conditional on the schedule exclusions and static witness of Note 12."""
from cert import *
from geo import grad
I.dps=50
C0=1;H0=-1
for i in range(96):
    t=v(i,i+1)/2
    V=D('.025');y=D('.02125')
    aa,cc,ee,f,g=grad(16+t*V,D('3.98')+t*y)
    cur=(D('1.05')-t*D('.001'))*(aa*V**2+2*cc*V*y+ee*y*y)-D('.002')*(f*V+g*y)
    C0=min(C0,cur.a)
    aa,cc,ee,f,g=grad(D(30),5-t*V)
    H0=max(H0,(D('.95')*ee*V**2).b)
print('curvatures',float(C0),float(H0))
# Constant spatial profiles for monotone enclosures
def coeff(w,d,b):
    pairD=(str(d),)*2;pairB=(str(b),)*2
    Y=heats(w,pairD,pairB)[0]
    return Y[0]/A,Y[1]
lo=16506985160;hi=16511000000
assert D('.01650698517')+D('3e-6')*E(D('.41')*D('.049'))<D('.016511')
h1,hp=coeff(hi,30,5)
h3,hp3=coeff(hi,30,3.8)
h2,hp2=coeff(lo,30,5)
c1,cp=coeff(lo,16,3.98)
c3,cp3=coeff(lo,17.2,5)
c2,cp2=coeff(hi,16,3.98)
hu=D('2.944');hl=D('2.9398');cl=D('2.943')
H1=D('.95')*hu*(h1*D('.009')+hp*p*(F+D('.03')))
H3=D('.95')*hu*hp3*p*(F+D('.03'))+D('1e-12')
H2=D('.95')*hl*h2*D('.009')
Hself=D('.95')*hl*hp2*pmax*F
C1=D('1.05')*cl*(c1*A+cp*pmax*F)
C3=D('1.002')*cl*cp3*pmax*F
C2=D('1.05')*hu*(c2*A+100*B(D('.016511'),D(16),D('3.98'))*pmax*q/D('.016')/sq(pi)*L*Fplus*4/pi*E(D('.036')))
Cself=D('1.05')*hu*cp2*p*Fplus
# Bound displacement. k-th sample has <= k+0.068 completed probe masses, k starts at 0.
assert D('.05')*D('.536')*Fplus/F*pmax*L*10**6<D('.027')
assert D('3')*D('.00041')*E(D('.00041')*49)<D('.0013')
assert 100*F*D('1.05')*D('.036')<D('.0024')*1000
assert D('.009')+3*pmax*L*q/D('.016')/sq(pi)<D('.01')
assert D('1.05')*100*3*D('.536')*D('.01')*4/pi*E(-D('3.6')*D('16.99'))<D('1e-12')
# normalized 4*upper = U0 - U1*x/T - U2*exp(-3.63x)+ U3*exp(-3.6x) - U4*x(T-x)
merr=D('.0024')*(2*D('.0013')*D('2.52')+D('.027')*(1+2*D('.068')+2*D('.129')))
assert D('2.5')/D('19.5')<D('.129')
U0=H1-C1+Cself-Hself+merr
U1=H1-C1-H3+C3
U2=H2;U3=C2;U4=(C0-H0)/2
print('coefficients',*(float(y.mid) for y in [U0,U1,U2,U3,U4]))
assert U1>U4*48**2
def upper(x):
    return (U0-U1*x/48-U2*E(-D('3.63')*x)+U3*E(-D('3.6')*x)-U4*x*(48-x))/4
def derivative(x):
    return (-U1/48+U2*D('3.63')*E(-D('3.63')*x)-U3*D('3.6')*E(-D('3.6')*x)-U4*(48-2*x))/4
todo=[(78000000,250000000)]
best=0
while todo:
    l,h=todo.pop()
    x=v(l,h)/10**8
    if derivative(x)>0:y=upper(x.b)
    elif derivative(x)<0:y=upper(x.a)
    elif h-l<=2:y=upper(x)
    else:
        j=(l+h)//2;todo.extend([(l,j),(j,h)]);continue
    best=max(best,y.b)
print('upper',best)

assert best<D('.11067')

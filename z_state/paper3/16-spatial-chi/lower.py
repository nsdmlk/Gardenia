"""Interval comparison. Geometry in mm, time in ms except L and SI widths."""
from core import *
from geo import grid
I.dps=45
u=U.a;Z=D('.016539')
Bmax=D('.536')
assert B(Z,D(16),0)<Bmax
assert 100*F*D('1.05')*D('.036')<D('2.4')
assert 30*D('.00041')*E(D('.00041')*49)<D('.0126')
assert 30*E(D('.00041')*52)<31
assert D('1.21')*E(-15200*D('.001'))<D('.000001')
assert D('.039')*D('1.805')*E(-(D(5)/16)**2)*B(u,D(30),D(5))*D('.002')*D('.999999')*10**6>37
for i in range(160,300):
    assert D('.039')<K(W,v(i,i+1)/10000)<D('.05')
assert (E(-D(1))-E(-E(D('.08'))))*100>D('2.9398')
assert D('.009')+4*L*pmax*q/(D('.016')*sq(pi))<D('.01')
assert 4*L*pmax*D('.05')*Bmax*(F+D('.03'))/F*10**6<D('.113')
assert 100*D('1.05')*F*D('.036')<D('2.4')
assert D('.009')*pi/u*E(pi**2*D('.12')*L/u**2)<D('1.8')
def rr(y):return (1-E(-y))/y
def rate(chi,w):return chi*pi**2/(1000*w*w)
def cooling(t,c):return min(D(1),4/pi*E(-rate(c,Z)*(t-D('.01'))))
# core >= c, edge/core >= r, layer fraction <= f
def bound(x,c,r,f,cap=None):
    c,r,f,x=map(lambda z:D(str(z)),(c,r,f,x))
    T=x/48;V=x*(48-x)/2
    motion=D('.0024')*(D('.113')+D('.0126')*(2*x+D('.02')))
    J=D('1.05')*D('294.4')*Bmax
    P0=pmax*q*L/(D('.016')*sq(pi))*(F+D('.03'))
    cold=motion+D('.000273')*V+J*(D('.0001')+P0*(D('.5')+2*T))
    tau=Z**2/c*(1/pi**2+(1/r-1)*f*(2-f)/8)
    hot=D(100)
    for k in range(16,30):
        dmin=max(D(16),D(k)-D('.025')*x)
        bend=D('.000093') if k-D('1.2')>=27 else D('.000409')
        init=D('.95')*D('293.98')*D('.0072')*2/pi*B(u,D(k+1),D(5))*rr(rate(D('.4'),u)*D('.01'))
        # Unweighted mass bound by energy for the homogeneous component
        coeff=D('1.05')*D('294.4')*Z*1000/(sq(pi)*dmin)
        residual=D('.009')/sq(D(2))*E(-x/1000/tau)+P0 if cap is None else D(cap)+D('.01')*(Z-u)/Z
        val=(1-T)*init-coeff*(residual+P0/2)-motion-bend*V
        hot=min(hot,val.a)
    return cold.b,hot.a
if __name__=='__main__':
 for X in [1.4,6]:
    for c,r,f in [(.1,.1,.375),(.08,.05,.25),(.08,.1,.25),(.08,.05,.375),(.08,.01,.125),(.01,1,.375)]:
        a,b=bound(X,c,r,f)
        print(X,c,r,f,*[round(float(t.mid),7) for t in [a,b,(a+b)/2,(b-a)/4]])
    for cap in ['.001','.0015','.002','.0025','.003']:
        a,b=bound(X,.01,.001,.375,cap)
        print(X,cap,*[round(float(t.mid),7) for t in [a,b,(a+b)/2,(b-a)/4]])

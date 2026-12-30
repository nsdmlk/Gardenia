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
def cert(x,lo,hi,hot=".009",cold=".00002",dark=None):
    x=D(str(x));lo=D(str(lo));hi=D(str(hi))
    past=[D(0)]
    n=len(past)+2
    r=x/48;V=x*(48-x)/2
    motion=D('.0024')*(D('.113')+D('.0126')*(2*x+D('.02')))
    J= D('1.05')*D('294.4')*Bmax
    gain=J*pmax*q*L/(D('.016')*sq(pi))*(F+D('.03'))
    C=motion+D('.000273')*V+J*D(cold)+gain*(D('.5')+r*sum(cooling(48-t,lo) for t in past+[x]))
    # Relative weight of the negative initial mode versus the positive first one.
    rho=(1+D('.001')*x/D('.95'))*(Z/u)**3*(D('2.944')/D('2.9398'))*E(D('.025')*x*(D(1)/16+D(10)/256))
    # Geometric partition by first d. All bins include boundary.
    H=D(100)
    for k in range(16,30):
        dmin=max(D(16),D(k)-D('1.2'))
        dmax=D(k+1)
        bend=D('.000093') if dmin>=27 else D('.000409')
        initial=D('.95')*D('293.98')*D(hot)*2/pi*B(u,dmax,D(5))*rr(rate(hi,u)*D('.01'))
        factor=1-r-rho*E(-rate(lo,Z)*x if dark is None else -rate(D(dark),Z)*(x-D('.01')))
        assert factor>0
        heat=gain*16/dmin*B(Z,dmin,0)/Bmax*(D('.5')+sum(cooling(x-t,lo) for t in past))
        H=min(H,(initial*factor-heat-motion-bend*V).a)
    return C.b,H.a

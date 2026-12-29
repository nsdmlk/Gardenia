"""Gardenia 08. Python 3, SI units except inputs in mm and output in percentage points. Numerical evaluation of analytic bounds, not interval arithmetic."""
from math import erf,exp,pi,sqrt,cos,erfc
d=.01904
u=.01650698516
z=.016539
L=1e-5
F=1-exp(-1)
Q=4.365363490834583/(d*sqrt(pi))
lam=.1*pi*pi/u**2
def overlap(w,mm):
    b=mm/1000
    return (erf((w/2+b)/d)+erf((w/2-b)/d))/2
def mode(n):
    return sum(u/(d*sqrt(pi))*exp(-((i+.5)*u/(2*n*d))**2)*cos(pi*(i+.5)/(2*n)) for i in range(n))/n
m=mode(10000)-8/(24*10000**2)-1e-11
assert abs(mode(20000)-m)<1e-8
R=(1-exp(-lam*L))/(lam*L)
assert 8*exp(.012*8)*exp(-exp(.012*8))>2.9
assert .009+1.995*Q*L<.012
C=100*overlap(z,0)*(F+3*(.00002+1.995*Q*L/2))
def hot(b,wait=0):
    g=exp(-(b/1000/d)**2)
    h=.009*exp(-lam*wait)*R+1.805*Q*F*g*(1-R)/lam
    return 100*(F*overlap(u,b)+2.9*m*g*h)
def upper(b):
    return 100*overlap(z,b)*(F+3*(.009+1.995*Q*L/2))
def radius(b,wait=0):return (hot(b,wait)-C)/2
def limit(fun):
    lo,hi=0,10
    for i in range(60):
        mid=(lo+hi)/2
        if fun(mid)>0:lo=mid
        else:hi=mid
    return lo
print("cold upper",C,"cold lower",100*F*overlap(u,0))
print("offset mm, hot lower, midpoint, margin pp, hot upper, second um, paired error upper for bias .05 and sigma .05 pp")
for b in [0,.5,1,1.5,2,2.5,3,3.5,4,5,8,10]:
    print(b,*[round(x,7) for x in (hot(b),(hot(b)+C)/2,radius(b),upper(b),.0447*1.805*overlap(u,b)*.999999*1000*exp(-(b/1000/d)**2),min(1,erfc((radius(b)-.05)/(.05*sqrt(2)))))])
for b in [0,1,1.5,2]:
    print("preprobe delay us",b,[round(radius(b,t/1e6),6) for t in [0,50,100,200,500,1000]])
for e in [0,.05,.1,.15,.2]:
    print("offset limit mm",e,limit(lambda b:radius(b)-e))
print("old threshold",limit(lambda b:hot(b)-29.67-.15))
print("max drift um",30*exp(.41*.052))
print("1% d change pp",100*F*(overlap(u,0)-overlap(u/1.01,0)))

def adjusted(b,e):
    upperC=C*overlap(z,max(0,b-e))/overlap(z,0)
    lowerH=hot(b+e)
    return (lowerH-upperC)/2,(lowerH+upperC)/2
for e in [.25,.5,1]:
    for b in [2,3,4,5]:
        print("known |offset| +/− error, margin, threshold",b,e,*adjusted(b,e))
print("delay 2mm us",1000*limit(lambda t:radius(2,t/1000)-.15))
assert hot(2)-.15>29.474>C+.15
assert upper(5)<100*F*overlap(u,0)

# Monotone linear power ramp over 100 us, area equal to 10 us flat
t=.0001
x=lam*t
rr=2*(1-(1+x)*exp(-x))/x**2
for b in [0,1,1.5,2]:
    H=100*(F*overlap(u,b)+2.9*m*exp(-(b/1000/d)**2)*.009*rr)
    print("ramp",b,H,(H-C)/2,(H+C)/2)


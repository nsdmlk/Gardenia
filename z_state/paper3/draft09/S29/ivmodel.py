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

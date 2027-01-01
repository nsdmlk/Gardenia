"""Independent reconstruction from Appendix A, in scaled coordinate y=W/rs."""
from interval import *
rs=I('1.9')/I(6).sqrt()
d=I('.01904')
h=rs**2/I('1021.7582426484306')
C=h*(rs/I('6.2')).sqrt()/(2*rs)
A=I('.01')**2; B=28*I('.02')**2; E=I('.015')**2
bpol=I('5.51')*rs/I('9.3')
Kscale=64*pi*pi.sqrt()*I('1e-7')*110200*h/bpol
B0=1-I(-1).exp()
def drift(w):
 y=w/rs
 return h*(-3/rs-w/(I('2.44')*I('1.9')**2))+C*(y/(y*y+A)+y/(y*y+B)-E/y**3)
def gradient(w):
 t=(w/rs)**2
 return -h/(I('2.44')*I('1.9')**2)+C/rs*((A-t)/(t+A)**2+(B-t)/(t+B)**2+3*E/t**2)
def kick(w):
 assert w<2*d
 return Kscale*(I('.102')/w+I('.07')/d-I('.021')*w/(d*d))
def dKick(w):return -Kscale*(I('.102')/w**2+I('.021')/d**2)
def kg(w):
 y=w/d
 return Kscale/d/pi.sqrt()*(I('.102')+I('.07')*y-I('.021')*y*y)
def area(w):
 # integrated alternating series for unnormalised Gaussian
 z=-(w/(2*d))**2;term=I(1);total=term
 for j in range(1,12):
  term=term*z/j
  if j==11:return w/d/pi.sqrt()*I((total+term/23).l,total.h)
  total+=term/(2*j+1)
def root():
 l=16506985160000000;h=16506985170000000
 scale=10**18
 assert drift(I(l)/scale)<0<drift(I(h)/scale)
 while h-l>1:
  m=(l+h)//2;v=drift(I(m)/scale)
  if v<0:l=m
  else:assert v>0;h=m
 return I(l,h)/scale
U=root()
e=U/8
W0=U+I('.002')
low=I('.015');high=I('.0186');T=I('.0501');p=I('1.98')
Z=I(1)/1500
def psi(y):return (1+y)*(1+y).sqrt()-1
def P(y):return 1-(-((8*y).exp())).exp()

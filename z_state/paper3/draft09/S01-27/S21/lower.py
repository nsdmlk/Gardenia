from certificate import *
from mpmath import mp
import numpy as np
from scipy.optimize import brentq
mp.dps=95
I.dps=95
C=I.cos;S=I.sin
def char(k,c,s):
 return c(3*k/4)*c(k/2)-2*s(3*k/4)*s(k/2)
def roots():
 fun=lambda x:char(x,np.cos,np.sin)
 grid=np.arange(.01,81,.1)
 for a0,b0 in zip(grid,grid[1:]):
  if fun(a0)*fun(b0)>=0:continue
  x=mp.findroot(lambda x:char(x,mp.cos,mp.sin),brentq(fun,a0,b0))
  a,b=[str(x+i*mp.mpf('1e-74')) for i in [-1,1]]
  assert D(str(a0))<D(a)<D(b)<D(str(b0))
  assert char(D(a),C,S)*char(D(b),C,S)<0
  yield iv(a,b)
def wave(k,t,l,r):
 assert abs(k)>D('1e-20')
 return (S(k*r+t)-S(k*l+t))/k
def seg(k):
 b=D('.75')
 return [(D(1),k,D(0),D(0),b),(C(k*b),2*k,-2*k*b,b,D(1)),(-2*S(k*b),2*k,-2*k*b-pi/2,b,D(1))]
def gauss(k,t,l,r,y):
 # moments of cos(kx+t), sin(kx+t)
 sr,sl,cr,cl=S(k*r+t),S(k*l+t),C(k*r+t),C(k*l+t)
 a,b=(sr-sl)/k,(cl-cr)/k
 v=a
 for i in range(1,25):
  a,b=(r**i*sr-l**i*sl-i*b)/k,(l**i*cl-r**i*cr+i*a)/k
  if i%2==0:v+=(-y)**(i//2)*a/factorial(i//2)
 return v+iv(-1,1)*(r-l)*y**13/factorial(13)
@lru_cache(None)
def modes():
 out=[]
 ks=[pi*(D('.5')+i) for i in range(20)]
 co=[D('1.799')*u/k**2*E(-4*chi*k**2*10*us/u**2) for k in ks]
 assert E(-4*chi*(20*pi)**2*10*us/u**2)<D('1e-23')
 for k in roots():
  pieces=seg(k)
  N=sum(a*a*(r-l+wave(2*w,2*t,l,r))/2 for a,w,t,l,r in pieces)
  _,w,t,l,r=pieces[1]
  N+=pieces[1][0]*pieces[2][0]*wave(2*w,2*t-pi/2,l,r)
  T=sum(v*a*(wave(w+j,t,l,r)+wave(w-j,t,l,r))/2 for a,w,t,l,r in pieces for j,v in zip(ks,co))
  out.append((k,N,T))
 return out,sum(v*v/2 for v in co)
@lru_cache(None)
def project(zstr,hot):
 z=D(zstr);y=((z if hot else u)/(2*d))**2
 vals,norm=modes()
 res=sum((-2*y)**i/factorial(i)/(2*i+1) for i in range(21))+iv(-1,1)*(2*y)**21/factorial(21)
 base=sum((-y)**i/factorial(i)/(2*i+1) for i in range(21))+iv(-1,1)*y**21/factorial(21)
 out=[]
 for k,N,T in vals:
  B=sum(a*gauss(w,t,l,r,y) for a,w,t,l,r in seg(k))
  res-=B*B/N;norm-=T*T/N
  out.append((4*chi*k*k/(u if hot else z)**2,T*B/N,B*B/N))
 assert res>0 and norm>0
 return out,base,res,norm
def calc(zstr,hot,t):
 z=D(zstr);p=pm if hot else pp
 total=(10+t)*us;age=total+10*us
 M=((D('.9')*z if hot else D('.00002'))+F/L)*E(pp*Q*L*total)-F/L
 slope=(E(-1)-E(-E(8*M)))/M if hot else L
 g=p*Q*slope*(E(-(z/(2*d))**2) if hot else 1)
 modes0,base,res,norm=project(zstr,hot)
 vals=[v if hot else D(0) for lam,v,b in modes0]
 correction=M/u*(D('.41')*(z-u)*age+(0 if hot else z-u))
 correction+=sqrt(res*norm)+D('1e-22') if hot else D('.00002')+p*Q*F*total*res
 correction*=E(g*total)
 avg=[]
 for gap,length in [(0,10),(10,t)]:
  T=length*us;val=D(0)
  for j,(lam,v,b) in enumerate(modes0):
   init=vals[j]*E(-gap*us*lam)
   l=lam-g
   assert l>0
   r=E(-l*T);R=(1-r)/(l*T)
   src=p*Q*F*b/l
   val+=init*R+src*(1-R)
   vals[j]=init*r+src*(1-r)
  avg.append((u if hot else z)/(d*sqrt(pi))*(base*F+slope*(val+(-correction if hot else correction))))
 return avg
def test(zstr,t):
 cold=calc(zstr,False,t);hot=calc(zstr,True,t)
 area=lambda v:us*(10*v[0]+t*v[1])
 a=D('.41')
 lap=15200*D(88400)/((15200+a)*(88400+a))
 C0=K(u)*pp*area(cold)/F
 H=K(D(zstr))*pm*area(hot)/F*E(-a*(20+t)*us)*(lap-D('.000001'))
 show('t C H gap cold hot',D(t),C0*10**9,H*10**9,(H-C0)*10**9,cold[0]*100,hot[0]*100)
 return C0*10**9,H*10**9,cold[0]*100,hot[0]*100
if __name__=='__main__':
 print(len(modes()[0]))
 for t in (85,120,160,200,260):
  test(str(.016507+int((t+10)*45)*1e-9),t)

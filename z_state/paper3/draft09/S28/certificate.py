"""Local signs only, not a validated time integrator. mpmath intervals."""
from mpmath import iv as I
I.dps=30
D=I.mpf
pi=I.pi
def G(u):return 8*I.exp(8*u-I.exp(8*u))
def pieces(w,a,e,hh,n=1024):
 m=D([-1,1]);d=D('.01904')
 def local(x):
  c=I.cos(pi*x/2)
  h=sum(D(r)*I.cos(j*pi*x/2) for j,r in hh)
  p=a*(c+e*h*m);b=w/(d*I.sqrt(pi))*I.exp(-(w*x/(2*d))**2)
  return h,p,b,c
 v=D(0);t=D(0);g=D(0)
 for i in range(n):
  x=D([i,i+1])/n
  h,p,b,c=local(x)
  v+=c*b*G(p)*h/n
  t+=b*G(p)*h/n
  g+=D('1.5')*I.sqrt(1+p)*h/n
 return v,t,g
w=D('.1247');a=D('.05');e=D('.0001')
hh=[(3,9),(5,5),(7,-14)]
bound=e*sum(abs(r)*j**3*I.exp(D('.01')*(j*j-1)) for j,r in hh)
assert bound<1
val,t,g=pieces(w,a,e,hh)
print('c1 linear coupling: curvature ratio',bound)
print('c1-weighted integrand, integrated for all interpolation parameters',val)
assert val>0
print('Delta int c1 b F',2*a*e*val)
# U bracket and proof for pure resistive case (also DRAFT07 at U)
wm=D(['.01650698516','.01650698517'])
rs=D('1.9')/I.sqrt(6)
def drift(x):
 return -3/rs-x/(D('2.44')*D('1.9')**2)+I.sqrt(rs/D('6.2'))/2*(x/(x*x+(D('.01')*rs)**2)+x/(x*x+28*(D('.02')*rs)**2)-(D('.015')*rs)**2/x**3)
assert drift(wm.a)<0 and drift(wm.b)>0
A=D('.009');d=D('.01904');p=D([0,'.009'])
L=A*(pi/2)**2*D('1.154')
beta=(wm/(2*d))**2
dec=2*beta-8*(I.exp(8*A)-1)*L
minval=wm/(d*I.sqrt(pi))*I.exp(-beta)*G(p)
assert dec>D('.35') and minval>D('1.07')
assert D('.75')*L<D('.02')
print('U: log-decay, bFprime, correction',dec,minval,D('.75')*L)
print('PASS')

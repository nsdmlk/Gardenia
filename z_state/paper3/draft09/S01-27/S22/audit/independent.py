"""Independent arithmetic and full-window statistical cross-check. No study imports."""
import numpy as np
from scipy.linalg import matmul_toeplitz
from scipy.sparse.linalg import LinearOperator,cg
from scipy.special import ndtr,ndtri
from scipy.stats import ncx2
import mpmath as m
m.mp.dps=45
p=m.pi
d=m.mpf('.01904')
a=m.mpf('1.9')
r=a/m.sqrt(6)
h=r*r/m.mpf('1021.7582426484306')
def f(w):
 return h*(-3/r-w/(m.mpf('2.44')*a*a)+m.sqrt(r/m.mpf('6.2'))/2*(w/(w*w+(r/100)**2)+w/(w*w+28*(r/50)**2)-(r*15/1000)**2/w**3))
U=m.findroot(f,(.016,.017));V=m.findroot(f,(.05,.06))
assert .01650698516<U<.01650698517 and .05837333820<V<.05837333821
print('U,V in metres',U,V)
F=lambda v:1-m.exp(-m.exp(8*v))
c=lambda k,x:m.cos(k*p*x/2)
def absorption(sign):
 W=m.mpf('.1247')
 return m.quad(lambda x:W/d/m.sqrt(p)*m.exp(-(W*x/2/d)**2)*F((c(1,x)+sign*(2*c(1,x)+3*c(3,x)-5*c(5,x))/1000)/20),[0,1])
gap=absorption(1)-absorption(-1)
assert gap>0
print('initial absorption difference',gap)
L=m.mpf('.0001');Q=m.mpf('4.365363490834583')/d/m.sqrt(p)
lo=m.mpf('.0165071925');hi=m.mpf('.0165071933')
b=lambda w:m.erf(w/(2*d))
y=p*p*L/10/lo**2
cold=1e9*.044784*.1002*L*b(hi)*(1+3*(.00002+.1002*Q*L/2)/F(0))
hot=1e9*.04478*.099*L*(1-88400/73200*m.exp(-15200*.0009))*(b(lo)+2.9*.28*.009*(1-m.exp(-y))/y/F(0))
print('residual cold and hot margins (nm)',(lo-U)*1e9-cold,hot-(hi-U)*1e9-.082)
assert cold<207.15 and hot>208.29
Z=.016539;sig=.015/np.sqrt(8*np.log(2));tau=Z**2/(np.pi**2*.4)
P=.095*4.365363490834583*1e-5*(float(F(0))+.03)/(.03*np.sqrt(np.pi))
D=np.sqrt(3e8)*(2*Z/(np.pi*sig*np.sqrt(2*np.pi))*.0072*np.sqrt(tau/2)+3*P*np.sqrt(1e-5+8*tau/np.pi**2))
print('distance ceiling and error floor',D,ndtr(-D/2))
assert D<.506 and ndtr(-D/2)>.4 and np.ceil((2*ndtri(.95)/D)**2)==43
# Dense thermal operator, FFT Toeplitz products and iterative linear solves.
N=4800;dt=1e-5;W=.016509985165;t=dt*np.arange(N)
first=(np.eye(1,N)[0]+.25*np.exp(-t/.0001))/3000
C=LinearOperator((N,N),matvec=lambda v:matmul_toeplitz(first,v),dtype=float)
def compute(n):
 dx=W/(2*n);x=(np.arange(n)+.5)*dx
 k=np.where(x<3*W/8,.1,.0001)
 G=np.diff(np.eye(n),axis=0)
 M=G.T@np.diag(2/(1/k[1:]+1/k[:-1]))@G
 M[-1,-1]+=2*k[-1]
 lam,V=np.linalg.eigh(M/dx**2)
 v=V.T@np.cos(np.pi*x/W)
 def kernel(e):
  return sum(np.exp(-.5*((x+j*e)/sig)**2) for j in [-1,1])*dx/(np.sqrt(2*np.pi)*sig)
 B=np.stack([kernel(e) for e in [-.001,.004,.009]])@V*v
 def bins(freq):
  z=-lam+2j*np.pi*freq
  return (np.exp(t[:,None]*z)*(np.expm1(z*dt)/(z*dt)))@B.T/2
 dc=bins(0).real;ac=bins(2000)
 gs=[];qs=[]
 for j in range(3):
  X=np.column_stack([np.ones(N),t/t[-1],dc[:,j],ac[:,j].real,ac[:,j].imag])
  def solve(b):
   y,info=cg(C,b,rtol=1e-12)
   assert info==0
   return y
  Y=np.stack([solve(b) for b in X.T]).T
  def gram(q):
   R=X[:,q:]-X[:,:q]@np.linalg.lstsq(X[:,:q].T@Y[:,:q],X[:,:q].T@Y[:,q:],rcond=None)[0]
   return R.T@np.stack([solve(b) for b in R.T]).T
  gs.append(gram(2));qs.append(gram(3))
 g=sum(gs);s=.0072*np.sqrt(np.linalg.eigvalsh(g[1:,1:])[-1])
 b=.0072*np.sqrt(g[0,0])
 lower=ncx2.cdf(-2*np.log(.05),2,s*s)-2*ndtr(b/2)+1
 q=sum(qs);e,U=np.linalg.eigh(q)
 loss=.0001*sum(np.linalg.norm(np.diag(1/np.sqrt(e))@U.T@l,2) for l in qs)
 upper=ncx2.cdf(ncx2.ppf(.95,2,(.0001*(np.sqrt(e[1])+loss))**2),2,(.0072*(np.sqrt(e[0])-loss))**2)
 print('cells, s, b, lower, upper',n,s,b,lower,upper)
 assert abs(lower-.062551)<.00003 and abs(upper-.069063)<.00003
for n in [128,256]:compute(n)
assert ndtr(ndtri(.95)+.05665-3.4238)<.0426
print('PASS')

import numpy as np
from scipy.special import erf
from scipy.optimize import minimize
from itertools import product
x=1.4;T=48;r=x/T
def vertices(l,h,v):
 b=T*v
 return [(l,l),(l,l+b),(l+b,l),(h,h),(h,h-b),(h-b,h)]
V=[vertices(16,30,.025),vertices(-5,5,.025),vertices(.95,1.05,.001)]
p=[.09975,.09025,.09975]
t=np.array([0,x,T])
k=(np.arange(100)+.5)*np.pi
z=(np.arange(400)+.5)/400
cc=np.cos(k[:,None]*z)/400
def study(v,W=16.537):
 d,b,a=np.array(v).reshape(3,2)@np.array([1-t/T,t/T])
 B=.5*(erf((W/2+b)/d)+erf((W/2-b)/d))
 G=np.exp(-((W*z/2)**2+b[:,None]**2)/d[:,None]**2)*np.cosh(W*z*b[:,None]/d[:,None]**2)
 M=cc@G.T
 lam=.4*k*k/W**2*1000;R=-np.expm1(-lam*.01)/lam/.01
 h=np.array(p)*4.36536/d/np.sqrt(np.pi)*.63212
 heat=2*((M*M).T@((1-R)/lam))*h
 heat[1]+=2*np.sum(M[:,0]*M[:,1]*R**2*np.exp(-lam*(x-.01)))*h[0]*.01
 val=100*(B*(1-np.exp(-1))+2.943*W/d/np.sqrt(np.pi)*(heat+M[0]*R[0]*.00002*np.exp(-lam[0]*t)))
 return np.dot([1-r,-1,r],a*val)
if __name__=='__main__':
 for val,v in sorted([(study(v),v) for v in product(*V)],reverse=True)[:8]:
    print(val,v)
    f=lambda y:-study([v[0],y,v[2]])
    m=minimize(f,v[1],bounds=[(-5,5)]*2,constraints=[dict(type='ineq',fun=lambda y:1.2-abs(y[1]-y[0]))],tol=1e-12)
    print(-m.fun,m.x)

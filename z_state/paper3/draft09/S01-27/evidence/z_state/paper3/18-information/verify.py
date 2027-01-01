from filters import *
from scipy.stats import ncx2
from scipy.linalg import toeplitz
from scipy.optimize import brentq
from scipy.integrate import quad
def phase(m,N,mult=1,eta=.25):
 X=design(m,N)
 G=X.T@inv(X,eta=eta)*B*dt
 J=G[1:3,1:3]-G[1:3,3:]@np.linalg.solve(G[3:,3:],G[3:,1:3])
 lo,hi=np.sqrt(np.linalg.eigvalsh(J)*mult)
 cold=.0001*1.0001*hi;hot=.0072*.9999*lo
 crit=ncx2.isf(.05,2,cold**2)
 return cold,hot,crit,ncx2.cdf(crit,2,hot**2)
def minimum(m,N):
 for k in range(1,100001):
    if phase(m,N,k)[-1]<=.05:return k
def search(m,N):
    r=phase(m,N)
    def err(k):
        a,b=r[:2]
        return ncx2.cdf(ncx2.isf(.05,2,k*a*a),2,k*b*b)-.05
    v=brentq(err,0,1e6)
    return v,int(np.ceil(v))
if __name__=='__main__':
 for c,ed in [(.4,None),(.1,None),(.01,None),(.1,.0001)]:
    m=modes(c,.004,ed)
    print('phase',c,ed,phase(m,4800),search(m,4800))
    X=design(m,100)
    R=np.eye(100)+.25*toeplitz(np.exp(-np.arange(100)/10))
    assert np.max(abs(np.linalg.solve(R,X)-inv(X)))<1e-12
    # independent whitening and nuisance elimination via least squares
    Z=np.linalg.solve(np.linalg.cholesky(R),X)
    y=Z[:,0]+Z[:,1]
    d=np.linalg.norm(y-Z[:,3:]@np.linalg.lstsq(Z[:,3:],y,rcond=None)[0])*delta*np.sqrt(B*dt)
    assert abs(d-calc(m,100)[2])<1e-10
    for j in [0,1,7]:
        q=quad(lambda t:(m[1]@np.exp(-m[0]*t))*(1+np.cos(om*t))/2,j*dt,(j+1)*dt,epsabs=1e-15)[0]/dt
        assert abs(q-X[j,0]-X[j,1])<1e-9
    if ed:
        for k in [3,4,5,8,16]:
            i,j=6,4800
            if phase(m,j,k)[-1]>.05:continue
            while i<j:
                p=(i+j)//2
                if phase(m,p,k)[-1]<=.05:j=p
                else:i=p+1
            print('phase first',k,i,phase(m,i,k)[-1],phase(m,i-1,k)[-1])
        # exact layered eigenvalue flux matching
        h=W/2; core=.75*h;layer=h-core
        def char(lam):return np.sqrt(c)*np.tan(np.sqrt(lam/c)*core)-np.sqrt(ed)/np.tan(np.sqrt(lam/ed)*layer)
        root=brentq(char,.0001,30)
        print('exact layer tau',1/root)
        assert abs(root/m[0][0]-1)<3e-5
        for freq0 in [0,2000,10000,20000]:
            V=design(m,4800,omega=2*np.pi*freq0)
            y=V[:,0]+V[:,1]
            print('frequency',freq0,delta*np.sqrt(B*dt*y@inv(y)))
        for N in [600,4800]:
            print('phase resources',N,search(m,N))

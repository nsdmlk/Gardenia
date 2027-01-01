from filters import *
from functools import lru_cache
from scipy.linalg import eigh
from scipy.stats import ncx2
from itertools import product
N=4800
A=.0072;C=.0001;z=norm.isf(.05)
@lru_cache(64)
def states(x,n=128,f=2000,N=N):
    return design(modes(.1,x/1000,.0001,n),N,omega=2*np.pi*f)
def geometry(pitch=5,off=4,rho=0,alpha=0,n=128,f=2000,N=N):
    x=np.array([-pitch,0,pitch])+off
    X=np.array([states(float(a),n,f,N) for a in x])
    O=np.exp(-((x[:,None]-x[None,:])*.001)**2/(4*sig**2))
    I=np.eye(3)
    E=(1-rho)*I+rho
    L=(1-alpha)*E+alpha*O
    return X,E,L
def metric(X,E,L,base=3):
    # apply profiled precision, then normalize the two quadrature templates
    m,n,k=X.shape
    vals,V=eigh(L,E)
    U=np.zeros((m,n,3))
    for j,r in enumerate(vals):
        D=X.transpose(1,0,2).reshape(n,-1)
        W=inv(D,eta=.25*r).reshape(n,m,k)
        U+=np.einsum('i,j,tjk->itk',V[:,j],V[:,j],W[:,:,:3])
    U*=B*dt
    if base:
        # nuisance columns have disjoint supports before whitening
        Q=np.zeros((m,n,m*base))
        for i in range(m):Q[i,:,i*base:(i+1)*base]=(X[i][:,[0,3,4]] if base==3 else X[i,:,3:])
        P=np.zeros_like(Q)
        for j,r in enumerate(vals):
            P+=np.einsum('i,tk->itk',V[:,j],inv(np.einsum('i,itk->tk',V[:,j],Q),eta=.25*r))
        P*=B*dt
        q=Q.reshape(m*n,-1);p=P.reshape(m*n,-1)
        U-= (p@np.linalg.solve(q.T@p,q.T@U.reshape(m*n,3))).reshape(U.shape)
    G=np.einsum('itk,itl->kl',X[:,:,:3],U)
    return U,G
def detector(X,E,L):
    U,G=metric(X,E,L,3)
    R=np.linalg.cholesky(G[1:,1:])
    return U[:,:,1:]@np.linalg.inv(R.T)
def response(F,X):
    return np.einsum('itk,itl->ikl',F,X[:,:,1:3])
def limits(H,ang=0,q=0):
    # independent gains and common multiplicative uncertainty q.
    M=H.sum(axis=0)
    loss=.0001*sum(np.linalg.norm(a,2) for a in H)
    s=np.linalg.svd(M,compute_uv=False)
    a=C*(1+q)*(s[0]+loss)
    b=A*(1-q)*max(0,s[1]-loss)
    crit=ncx2.isf(.05,2,a*a)
    miss=ncx2.cdf(crit,2,b*b)
    # directed statistic, estimated phase 0, residual |angle|<=ang
    v=M[:,0]/np.linalg.norm(M[:,0]);u=v@M
    val=u[0]*np.cos(ang)-abs(u[1])*np.sin(ang)
    low=A*(1-q)*(val-loss)
    high=C*(1+q)*(np.linalg.norm(u)+loss)
    return np.array([miss,norm.cdf(z+high-low),low-high,s[1],s[0]])
def row(args):
    X,E,L=args
    F=detector(X,E,L)
    H=response(F,X)
    v=np.array([1,1,0])
    ds=[delta*np.sqrt(v@metric(X,E,L,b)[1]@v) for b in [0,2]]
    return [*ds,*[norm.cdf(z-d) for d in ds],limits(H)[0],*[limits(H,np.deg2rad(a))[1] for a in [0,10,20,30]],limits(H,q=.05)[0]]
def emit(*args):print(*args,flush=True)
if __name__=='__main__':
 for p,e in [(0,4),(5,0),(5,4),(10,4),(15,4)]:
    for r,a in [(0,0),(.1,0),(.3,0),(0,.5),(0,1)]:
        emit('map',p,e,r,a,*np.round(row(geometry(p,e,r,a)),7))
 for p,e,r,a in [(0,4,0,0),(5,0,0,0),(5,4,0,0),(5,4,0,.5)]:
    X,E,L=geometry(p,e,r,a)
    F=detector(X,E,L)
    H=response(F,X)
    def root(i):
        if limits(H)[i]>.05:return -1
        return brentq(lambda t:limits(H,np.deg2rad(t))[i]-.05,0,90)
    emit('max angle',p,e,r,a,root(1))
    for df in [0,1,2,3,5,10,20]:
        Y=geometry(p,e,r,a,f=2000+df)[0]
        # rotate basis so reference error defined at mid-window
        t=-2*np.pi*df*N*dt/2
        K=response(F,Y)@np.array([[np.cos(t),np.sin(t)],[-np.sin(t),np.cos(t)]])
        emit('df',p,e,a,df,*np.round(limits(K,np.deg2rad(10))[:3],7))
 for f in [1500,2000,2700,5000,10000]:
    emit('freq',f,*np.round(row(geometry(f=f)),7))

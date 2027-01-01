from robust import *
# independent full Cholesky on a short interval
X,E,L=geometry(5,4,.1,.5,N=120)
from scipy.linalg import toeplitz,block_diag
cov=(np.kron(E,np.eye(120))+.25*np.kron(L,toeplitz(np.exp(-np.arange(120)/10))))/(B*dt)
V=np.linalg.cholesky(cov)
for base in (2,3):
 Z=np.linalg.solve(V,block_diag(*[x[:,[0,3,4] if base==3 else [3,4]] for x in X]))
 D=np.linalg.solve(V,X[:,:,:3].reshape(-1,3))
 U=D-Z@np.linalg.lstsq(Z,D,rcond=None)[0]
 assert np.allclose(U.T@U,metric(X,E,L,base)[1],atol=1e-6,rtol=1e-7)
# independent direct diagonal covariance and projected signal
X,E,L=geometry()
F=detector(X,E,L)
assert np.max(abs(np.einsum('itk,itl->ikl',F,X[:,:,[0,3,4]])))<1e-6
H=response(F,X).sum(axis=0)
s=np.linalg.svd(H,compute_uv=False)
rng=np.random.default_rng(19)
for mean in [.0001*s[0],.0072*s[1]]:
 v=rng.normal(size=(500000,2));v[:,0]+=mean
 cut=ncx2.isf(.05,2,(.0001*s[0])**2)
 rate=(np.sum(v*v,axis=1)<=cut).mean()
 ref=ncx2.cdf(cut,2,mean**2)
 print('MC miss or specificity',rate,ref)
 assert abs(rate-ref)<.0015
# phase response for ideal replicas, electron noise correlation thresholds
for phi in [0,10,20,30,40,None]:
 def err(r):
    Y,P,Q=geometry(0,4,r,0)
    H=response(detector(Y,P,Q),Y)
    return limits(H,0 if phi is None else np.deg2rad(phi))[int(phi is not None)]-.05
 if err(0)<0:
    r=brentq(err,0,.99)
    print('rho limit',phi,r,3/(1+2*r))
 else:print('rho limit',phi,'fails even at zero')
print('PASS')

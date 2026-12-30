from audit import *
# One fixed detector designed at zero. Interpolate neither position nor phase.
def scan(n=128,rho=0,alpha=0):
 X,E,L=geometry(5,0,rho,alpha,n)
 F=detector(X,E,L)
 v=response(F,X).sum(axis=0)[:,0]
 h=F@(v/np.linalg.norm(v))
 t=(np.arange(N)+.5)*dt-N*dt/2
 dz=W/(2*n);x=dz*(np.arange(n)+.5)
 k=np.where(x<.75*W/2,.1,.0001)
 face=2*k[1:]*k[:-1]/(k[1:]+k[:-1])
 a,V=eigh_tridiagonal((np.r_[0,face]+np.r_[face,2*k[-1]])/dz**2,-face/dz**2)
 def cells(freq):
    z=(-a+1j*freq)*dt
    return (np.exp(np.outer(np.arange(N),z))*((V.T@np.cos(np.pi*x/W))*np.expm1(z)/z/2))@V.T
 dc=cells(0).real
 ac=cells(om)
 assert np.max(abs(dc@((gauss(x,.005)+gauss(x,-.005))*dz)-X[0,:,0]))<1e-9
 es=np.linspace(-.004,.004,801)
 K=np.array([(gauss(x[None,:],e[:,None])+gauss(x[None,:],-e[:,None]))*dz for e in [es-.005,es,es+.005]])
 base=np.einsum('ix,iex->ie',h@dc,K)
 err=np.sum(abs(h))*(.0001*W/(sig*np.sqrt(2*np.pi))+5e-6*W/(sig**2*np.sqrt(2*np.pi*np.e)))
 w=np.sum(abs(h)*dc.sum(axis=1))*dz*2/(sig*np.sqrt(2*np.pi))
 for D in [0,1,2,3]:
    points=np.linspace(-D,D,100*D+1)
    wave=np.exp(2j*np.pi*np.outer(points,t))
    p=sum(((wave*h[i])@ac)@K[i].T for i in range(3))
    u=base.sum(axis=0)
    rad=err+w*(np.pi*dt*D+np.pi*N*dt*(.01 if D else 0))
    assert p.real.min()>0
    for phi in [10,20]:
        angle=np.deg2rad(phi)
        low=A*(np.min(u+p.real*np.cos(angle)-abs(p.imag)*np.sin(angle))-rad)
        high=C*(np.max(u+abs(p))+rad)
        print('location',n,rho,alpha,D,phi,low,high,norm.cdf(z+high-low),flush=True)
if __name__=='__main__':
 for n in (64,128):scan(n)
 scan(128,.1)

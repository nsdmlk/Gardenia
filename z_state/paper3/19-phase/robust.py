from audit import *
def obstruction(X,E,L):
    G=metric(X,E,L,2)[1]
    b=A*np.sqrt(G[0,0]);s=A*np.sqrt(np.linalg.eigvalsh(G[1:,1:])[-1])
    return b,s,ncx2.cdf(-2*np.log(.05),2,s*s)-(2*norm.cdf(b/2)-1)
def fixed(rho=0,alpha=0,phase=10,q=0,n=128):
    X,E,L=geometry(5,4,rho,alpha,n)
    F=detector(X,E,L)
    ref=response(F,X).sum(axis=0)[:,0]
    h=F@(ref/np.linalg.norm(ref))
    # Integrate all thermal modes analytically at f0, midpoint for additional phase only
    t=(np.arange(N)+.5)*dt-N*dt/2
    amp=np.sum(abs(h)*X[:,:,0])
    def margin(df=0,chirp=0,grid=0,wander=0):
        rot=2*np.pi*(df*t+.5*chirp*t*t)
        p=np.sum(h*(X[:,:,1]+1j*X[:,:,2])*np.exp(1j*rot))
        err=amp*(.0001+np.pi*dt*(abs(df)+abs(chirp)*N*dt/2)+np.pi*N*dt*grid+np.deg2rad(wander))
        angle=np.deg2rad(phase)
        lo=p.real*np.cos(angle)-abs(p.imag)*np.sin(angle)
        assert p.real>0
        return (1-q)*A*(lo-err),(1+q)*C*(abs(p)+err)
    for Df in [0,1,2,3,4,5]:
        vals=[margin(v,grid=.005 if Df else 0) for v in np.linspace(-Df,Df,200*Df+1)]
        low=min(p[0] for p in vals); high=max(p[1] for p in vals)
        print('fixed',rho,alpha,phase,q,n,Df,low,high,norm.cdf(z+high-low))
    if not rho and not alpha and phase==10 and not q and n==128:
        for ch in [100,250,500,1000]:
            lo,hi=margin(chirp=ch)
            print('chirp',ch,norm.cdf(z+hi-lo))
        for w in [1,2,3,5,10]:
            lo,hi=margin(wander=w)
            print('wander',w,norm.cdf(z+hi-lo))
if __name__=='__main__':
 for p,e,r,a in [(0,4,0,0),(0,4,.1,0),(5,0,0,0),(5,4,0,0),(5,4,.1,0),(5,4,0,.5),(10,4,0,0),(15,4,0,0)]:
    X,E,L=geometry(p,e,r,a)
    print('lower',p,e,r,a,*obstruction(X,E,L))
 for n in [32,64,128,256]:
    args=geometry(n=n)
    print('grid',n,obstruction(*args),row(args)[4])
 for r,a,ang,q in [(0,0,10,0),(0,0,20,0),(.1,0,10,0),(0,.5,10,0),(0,0,10,.05)]:
    fixed(r,a,ang,q)

from scan import *
from scipy.integrate import solve_ivp
def mixtures(mm,chi,grid=10):
    k=(np.arange(200)+.5)*np.pi
    ell=np.sin(k)/k
    def profile(s):
        co=2*ell*np.sinc(k*(1-s)/np.pi)*np.exp(-1.e-5*4*chi/(.001*mm)**2*k*k)
        return co/co.sum()
    def mu(s):return profile(s)@ell
    z=brentq(lambda s:mu(s)-target,0.,1.)
    def pair(s,t):
        r=(target-mu(s))/(mu(t)-mu(s))
        assert -1e-10<=r<=1.+1e-10
        return (1-r)*profile(s)+r*profile(t)
    keys=[(0.,1.),(z,z)]+list(product(np.arange(0,z,1/grid),np.arange(.3,1.,1/grid)))
    keys=[(s,t) for s,t in keys if s<=z<=t]
    return keys,np.array([profile(z) if s==t else pair(s,t) for s,t in keys])
def shape(v,x):
    return .05*v@np.cos(np.outer((np.arange(200)+.5)*np.pi,x))

from scipy.sparse import diags, bmat, csc_matrix
from focus import local
def fv(mm,chi,p,o,n,init,stiff=0.):
    w=mm*.001; dr=w/(2*n); delta=o*.001
    x=(np.arange(n)+.5)/n
    align=np.exp(-(delta/d)**2)
    b=w/(2*d*np.sqrt(np.pi))*(np.exp(-((w*x/2-delta)/d)**2)+np.exp(-((w*x/2+delta)/d)**2))
    def grad(u):
        return np.r_[0.,np.diff(u),-2*u[-1]]/dr
    def rhs(t,y):
        u=y[:-4]; jf,js,dw,dwo=y[-4:]
        g=grad(u)
        dep=b*(1-np.exp(-np.exp(8*u)))
        src=p*C*dep.mean()
        f,K=mre(w+dw)
        return np.r_[chi/dr*np.diff(g*(1+stiff*np.maximum(abs(g)/1.8-1,0)))+p*q/w*dep,
                     -nf*jf-src,-ns*js+src,f-align*K*(jf+js),mre(w+dwo)[0]]
    def jac(t,y):
        u=y[:-4]; jf,js,dw,dwo=y[-4:]
        a=abs(grad(u))/1.8
        m=chi/dr**2*(1+stiff*np.where(a>1,2*a-1,0));m[0]=0.;m[-1]*=2
        df=b*8*np.exp(8*u-np.exp(8*u))
        mat=diags([m[1:n],-m[:-1]-m[1:]+p*q/w*df,m[1:n]],[-1,0,1])
        bottom=np.zeros((4,n));bottom[1]=p*C*df/n;bottom[0]=-bottom[1]
        z=np.diag([-nf,-ns,0.,0.]); z[2,:2]=-align*mre(w+dw)[1]
        for j in [2,3]:
            h=1e-8; dy=np.zeros_like(y);dy[n+j]=h
            z[j,j]=(rhs(t,y+dy)[n+j]-rhs(t,y-dy)[n+j])/(2*h)
        return bmat([[mat,None],[csc_matrix(bottom),csc_matrix(z)]],format='csc')
    y0=np.r_[init(x),np.zeros(4)]
    sol=solve_ivp(rhs,[0.,.005],y0,method='BDF',jac=jac,rtol=3e-10,atol=2e-14,
                  t_eval=np.linspace(0,.005,501),max_step=.00002)
    assert sol.success
    g=(sol.y[-1]-sol.y[-2])*1e9
    return g[[10,50,100,200,500]],sol.y[:-4].max()*100,max(abs(grad(u)).max() for u in sol.y[:-4].T)
def check():
    table=[]
    for mm,c,p,o in [(100,.2,.3,0),(100,.2,.3,5),(124.7,ref,1,0),(50,.2,2,0),(160,.1,.25,20),(60,.1,2,19),(60,.1,2,20)]:
        fun=lambda x:modes(mm*.001,c,x)[0]
        if mm==100:
            prof={k:lambda x,a=a:a*np.cos(np.pi*x/2) for k,a in [('low',.005),('high',.05)]}
        elif mm==60:
            keys,v=mixtures(mm,c)
            assert np.allclose(keys[6],(0,.7))
            prof={k:lambda x,j=j:shape(v[j],x) for k,j in [('mix',0),('cap',1),('third',6)]}
        else:
            prof={names[j]:lambda x,j=j:fun(x)[j] for j in (0,1,2,3,4,5,6)}
        coarse=scan(mm,c,[(p,o)],extra=lambda x:np.array([f(x) for f in prof.values()]))
        fine=scan(mm,c,[(p,o)],256,2500,extra=lambda x:np.array([f(x) for f in prof.values()]))
        for stiff in ([0.,1.,5.,20.] if mm==100 else [0.]):
            for n in [128,256]:
                for j,(k,func) in enumerate(prof.items()):
                    g,heat,sl=fv(mm,c,p,o,n,func,stiff)
                    for i,h in enumerate(T):
                        table.append(dict(W_mm=mm,chi=c,power=p,offset_mm=o,profile=k,stiff=stiff,cells=n,ms=h,
                            gain_nm=g[i],max_theta_5ms_pct=heat,max_grad_5ms=sl,
                            coarse_nm=coarse[i][0,j] if not stiff else '',fine_nm=fine[i][0,j] if not stiff else ''))
        print(mm,o,flush=True)
    write('validation.csv',table)
if __name__=='__main__':
    data=[]
    for mm,c in product([98.,100.,102.],[.195,.2,.205]):
        data.extend(local(mm,c,list(product([.29,.30,.31],[0,2,4])),144,1000))
    write("neighbors.csv",data)
    check()

"""Cycle 1 sensitivity audit. All times in ms except tau."""
import csv,itertools
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
from eccd_inverse import labels,X,Y,tau,root,ref
from gardenia.physics.mre import MREParameters,MagneticIsland

W,D,B=np.array([(float(u),float(v),int(k=='B')) for u,v,k in labels]).T
def rms(v):return np.sqrt(np.mean(v**2))
def terms(p,rho,eta,alpha,u):
    j=np.where(B,(.8942*u+.1088)*1e6,110200)
    d=np.where(B,.0079*u+.0189,.01904)
    a=u/d
    eff=.07*a*a+(.34-.07*a*a)*np.where(a<2,.3*a,np.exp(-1/a))
    I=p.current_factor*np.pi**1.5*p.rs*d*j
    cd=16/np.pi*4*np.pi*1e-7*p.lq*I*eff*eta*np.exp(-alpha*(D/d)**2)/(p.rs*p.btheta*u*u)
    return free(p,rho,u),cd
def free(p,rho,u):
    return -p.m/p.rs-u/(2.44*p.a_m**2)+np.sqrt(p.epsilon)*p.beta_p*rho/u*(
        u*u/(u*u+(.01*p.rs)**2)+u*u/(u*u+28*(.02*p.rs)**2)-(.015*p.rs/u)**2)
def run(n):
    z,v=np.polynomial.legendre.leggauss(n)
    out=[]
    for ep,l,m,rho,eta,alpha in itertools.product(['local','global'],['unit_m','q_gradient'],[1,2],[1,.8,1.2],[1,.8,1.2],[1,2]):
        p=MREParameters(epsilon_mode=ep,lengths_mode=l,current_factor=m)
        key=[ep,l,m,rho,eta,alpha]
        def grid(end):
            e=np.array([W*0+a for a in [.001,.002,.005,.01]]+[np.where(B,.0378/.9842,.03808),W*0+.08,end])
            h=np.diff(e,axis=0)[:,None,:]/2
            u=e[:-1,None,:]+h*(1+z[None,:,None])
            f,k=terms(p,rho,eta,alpha,u)
            return 1000*h*v[None,:,None]/p.rs**2,f,k
        if rho==eta==alpha==1:
            for i,(_,off,sc) in enumerate(labels):
                model=MagneticIsland(p,sc,float(off))
                for u in [.002,.035,.1,W[i]]:
                    f,k=terms(p,rho,eta,alpha,np.array(u))
                    assert abs(model(0,u)-p.rs**2*(f-k[i]))<1e-9
        weights,f,k=grid(W)
        ucheck=np.unique(np.r_[np.linspace(.001,.22,4500),.03808,.0378/.9842])[:,None]
        hf,dk=terms(p,rho,eta,alpha,ucheck)
        ratio=np.max(hf/dk,axis=1)
        if max(ratio[ucheck[:,0]<=max(W)])>=1:
            out.append(key+['no_X'])
            continue
        tx=(weights/(k-f)).sum((0,1))
        anchor=X[6]/tx[6]
        for name,t in [('A',anchor),('B',X[7]/tx[7]),('LS',tx@X/(tx@tx)),('fixed',tau),('minus20',.8*anchor),('plus20',1.2*anchor)]:
            sol=solve_ivp(lambda _,u:p.rs**2*free(p,rho,u)/t,(0,2),W,rtol=1e-12,atol=1e-14)
            U=sol.y[:,-1]
            assert sol.success and min(U)>.08 and (np.diff(U.reshape(10,6),axis=0)>0).all()
            w,h,d=grid(U)
            if max(ratio[ucheck[:,0]<=max(U)])>=1 or np.any(d<=h):
                out.append(key+['no_Y',name,t])
                continue
            assert abs(U.reshape(10,6)-U.reshape(10,6)[:,0:1]).max()<1e-12
            def time(g):return t*(w/(g*d-h)).sum((0,1))
            x,y=t*tx,time(1)
            if key==['local','unit_m',1,1,1,1] and name=='fixed':
                assert abs(ref-[x,y]).max()<.03
            L=X+2000+y-x
            res=Y-L
            a=res.reshape(10,6)
            dif=(a[:,None]-a[None,:])[np.tril_indices(10,-1)]
            rise,fall=dif.max(),-dif.min()
            s=-t*(w*d/(d-h)**2).sum((0,1))
            A=np.column_stack([np.ones(60),L])
            q=s-A@np.linalg.lstsq(A,s,rcond=None)[0]
            def score(g):
                r=res+y-time(g)
                return rms(r-r.mean())
            opt=minimize_scalar(score,bounds=(max(.8,max(ratio[ucheck[:,0]<=max(U)])+1e-6,(h/d).max()+1e-6),1.2),method='bounded')
            out.append(key+['ok',name,t,rms(x/X-1)*100,rms(res),score(1),opt.x,opt.fun,a[8,1]-a[0,1],a[9,2]-a[2,2],min(rise,fall)/2,rms(s-s.mean())*.01,rms(q)*.01,min(U-W)*1e3,max(U-W)*1e3])
    return out
if __name__=='__main__':
    check=run(48)
    rows=run(96)
    assert len(rows)==len(check)
    assert all(a[:8]==b[:8] for a,b in zip(rows,check))
    print("max errors",np.max([abs(np.array(a[8:])-b[8:]) for a,b in zip(rows,check) if a[6]=='ok'],axis=0))
    with (root/'robust.csv').open('w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow('epsilon lengths current Lq_Lp eta alpha status calibration tau_s immediate_pct delay_ms shift_ms gain joint_ms B0_ms A1_ms bound_ms shift_signal_ms affine_signal_ms min_motion_mm max_motion_mm'.split())
        wr.writerows(rows)
    print(len(rows))

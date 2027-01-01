"""Synthetic slab + two-current + MRE test. SI units, x in [0,1].
Run python -B verify.py. No network or Gardenia checkout required.
Equations and constants from nsdmlk/Gardenia b17bef3, scenario A, centered.
"""
from pathlib import Path
import csv,math
from fractions import Fraction as R
import numpy as np
from scipy.special import roots_legendre
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
from scipy.optimize import root
out=Path(__file__).resolve().parent
W0=.1247
d=.01904
q=4.365363490834583
tau=1021.7582426484306
nf,ns=88400.,15200.
kappa=4/(np.pi**2*.001)
a=.05
def F(x):
    return -np.expm1(-np.exp(8*x))
def F1(x):
    z=np.exp(8*x)
    return 8*z*np.exp(-z)
def F2(x):
    return 8*(1-np.exp(8*x))*F1(x)
C=(1/ns-1/nf)**(-1)/F(0.)
def mre(w):
    # Local epsilon, unit lengths and Gaussian centered current, W/d>2.
    rs=1.9/math.sqrt(6)
    btheta=rs*5.51/(1.5*6.2)
    classical=-3/rs-w/(2.44*1.9**2)
    bs=math.sqrt(rs/6.2)*.5/w*(w*w/(w*w+(.01*rs)**2)
           +w*w/(w*w+28*(.02*rs)**2)-(.015*rs/w)**2)
    y=w/d
    assert y>2
    eff=.07*y*y+(.34-.07*y*y)*math.exp(-1/y)
    current=math.pi**1.5*rs*d*110200
    cd=16/math.pi*4*math.pi*1e-7*current*eff/(rs*btheta*w*w)
    return rs**2*(classical+bs)/tau,rs**2*cd/tau
def grid(n,m):
    z,w=roots_legendre(m)
    x,w=(z+1)/2,w/2
    modes=2*np.arange(n)+1
    B=np.cos(np.outer(x,np.pi/2*modes))
    b=W0/(d*np.sqrt(np.pi))*np.exp(-(x*W0/(2*d))**2)
    return modes,B,w,b
def diag(c,m=320):
    n,B,w,b=grid(len(c),m)
    T=B@c
    A=(w*b)@F(T)
    I=(w*b*B[:,0])@F(T)
    Tdot=-B@(1000*n**2*c)+q/W0*b*F(T)
    Adot=(w*b*F1(T))@Tdot
    return np.array([sum(c),w@T,-np.pi/2*(n*np.sin(n*np.pi/2))@c,
                     c[0],A,I,Adot,2*q/W0*I/(1000*c[0])])
def matched():
    # Finite-dimensional illustration only; existence in the paper does
    # not depend on these floating point roots.
    n,B,w,b=grid(7,320)
    s=(-1.)**np.arange(7)
    L=np.stack([np.ones(7),s/n,s*n,np.eye(7)[0]])
    Z=null_space(L)
    base=a*np.eye(7)[0]
    T=B@base
    H=w*b*F1(T)
    g=H@B
    gi=(H*B[:,0])@B
    td=-1000*T+q/W0*b*F(T)
    gd=(w*b*(F2(T)*td+F1(T)**2*q/W0*b))@B-1000*n**2*g
    D=np.vstack([g,gi,gd])@Z
    print('Jacobian on nullspace, determinant:',np.linalg.det(D))
    U,S,V=np.linalg.svd(D[:2])
    N=Z@V[-1]
    if gd@N<0:N=-N
    scale=.85*a/np.sum(n**3*abs(N)*np.exp((n**2-1)*.01))
    def h(v):
        return scale*(N+Z@V[:2].T@v)
    def gap(v):
        # Difference in absorption computed by expm1 to avoid cancellation.
        p=B@h(v)
        z=np.exp(8*(T-p))
        dF=np.exp(-z)*(-np.expm1(-z*np.expm1(16*p)))
        return np.array([(w*b)@dF,(w*b*B[:,0])@dF])/scale
    fit=root(gap,[0.,0.],tol=1e-10)
    assert np.linalg.norm(gap(fit.x))<1e-10
    dh=h(fit.x)
    return base+dh,base-dh
def trajectory(c,n,method,m,control='active'):
    modes,B,w,b=grid(n,m)
    init=np.zeros(n+3);init[:len(c)]=c
    def rhs(t,y):
        j1,j2,dx=y[-3:]
        Fw,K=mre(W0+dx)
        dep=w*b*F(B@y[:n])
        heat=-1000*modes**2*y[:n]+2*q/W0*(dep@B)
        S=C*(sum(dep) if control=='active' else F(0.)*sum(w*b))
        return np.r_[heat,-S-nf*j1,S-ns*j2,Fw-K*(j1+j2)]
    t=np.array([.0001,.001,.005])
    sol=solve_ivp(rhs,[0.,t[-1]],init,t_eval=t,method=method,rtol=3e-11,atol=2e-15,max_step=4e-5)
    assert sol.success
    return sol.y[-1]
def write(name,rows):
    with (out/name).open('w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
if __name__=='__main__':
    assert sum([2,3,-5])==0 and 2-R(3,3)-R(5,5)==0
    assert sum(abs(v)*n**3 for v,n in zip([2,3,-5],[1,3,5]))==708
    print('f, K, C',mre(W0),C)
    profiles=[]; results=[]
    e=np.eye(3)[0];h=np.array([2,3,-5])/1000
    for name,pair in [('explicit',(a*(e+h),a*(e-h))),('matched',matched())]:
        dp,dm=[diag(c) for c in pair]
        delta=dp-dm
        print(name,'A+,A-,diff,Adot diff:',dp[4],dm[4],delta[4],delta[6])
        print('derivative difference:',-mre(W0)[1]*(nf-ns)*C*delta[4 if name=='explicit' else 6])
        assert max(abs(delta[:2]))<1e-13
        if name=='explicit': assert delta[4]>0
        else: assert max(abs(delta[:6]))<2e-13 and abs(delta[6])>.0001
        for sign,c in zip(['plus','minus'],pair):
            n=2*np.arange(len(c))+1
            r=np.sum(abs(c-a*np.eye(len(c))[0])*n**3*np.exp((n**2-1)*.01))/a
            assert r<1
            record=dict(pair=name,sign=sign,curvature_bound_minus10us=r)
            record.update({'a'+str(i):u for i,u in zip(n,c)})
            record.update(dict(zip(['peak','mean','edge_derivative','first','A','I','A_dot','Pi'],diag(c))))
            profiles.append(record)
        for N,m,method,ctr in [(24,96,'BDF','active'),(48,192,'Radau','active'),
                               (72,384,'Radau','active'),(24,96,'Radau','constant')]:
            diff=1e9*(trajectory(pair[0],N,method,m,ctr)-trajectory(pair[1],N,method,m,ctr))
            print(name,N,ctr,'nm',diff)
            if ctr=='constant': assert max(abs(diff))<1e-4
            results.append(dict(pair=name,n=N,quadrature=m,solver=method,control=ctr,
                                delta_W_0p1ms_nm=diff[0],delta_W_1ms_nm=diff[1],delta_W_5ms_nm=diff[2]))
    profiles.sort(key=lambda r:-len(r))
    write('profiles.csv',profiles)
    write('widths.csv',results)

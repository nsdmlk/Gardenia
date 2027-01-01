"""Cross-check with cell-centred finite differences, Neumann/Dirichlet.
Same physical constants, F and width RHS. No Galerkin forward solver."""
import numpy as np
from scipy.fft import dct
from bounds import W0,d,q,C,nf,ns,kappa,F,mre,write,controls,pairs,names,out
import csv
def step_factors(z):
    h=np.expm1(z)
    return 1+h,h/z,(h-z)/z**2
def run(M,N):
    dt=.005/N
    x=(np.arange(M)+.5)/M
    k=(np.arange(M)+.5)*np.pi
    L=-4*kappa*(M*np.sin(k/2/M))**2
    E,A,B=step_factors(dt*L)
    e,a,b=step_factors(-dt*np.array([nf,ns]))
    def cost(u):
        return W0/d/np.sqrt(np.pi)*np.exp(-(x*W0/(2*d))**2)*F(u)
    def transform(v):
        return dct(v,type=4,norm="ortho",axis=1)
    profiles,_=controls(48)
    init=profiles@np.cos(np.outer(k[:48],x))*.05
    T=transform(init)
    current=np.zeros((len(T),2))
    dx=np.zeros(len(T))
    def velocity(dx,j):
        w=W0+dx
        # vectorized formula from the scalar model
        rs=1.9/np.sqrt(6)
        H=(rs**2/1021.7582426484306)*(-3/rs-w/(2.44*1.9**2)+
           np.sqrt(rs/6.2)*.5/w*(w*w/(w*w+(.01*rs)**2)
           +w*w/(w*w+28*(.02*rs)**2)-(.015*rs/w)**2))
        def eff(y):
            return .07*y*y+(.34-.07*y*y)*np.exp(-1/y)
        K=K0*(W0/w)**2*eff(w/d)/eff(W0/d)
        return H-K*j.sum(1)
    K0=mre(W0)[1]
    dep=cost(init)
    rows=[]
    for i in range(1,N+1):
        p=E*T+dt*A*q/W0*transform(dep)
        dep1=cost(transform(p))
        T=p+dt*B*q/W0*transform(dep1-dep)
        dep1=cost(transform(T))
        change=dt*C*np.array([-1,1])*(a*dep.mean(1)[:,None]+b*(dep1-dep).mean(1)[:,None])
        j=e*current+change
        v=velocity(dx,current)
        dx+=dt*.5*(v+velocity(dx+dt*v,j))
        dep,current=dep1,j
        if i in (N//50,N//5,N):
            for name,l,h in pairs:
                rows.append(dict(M=M,steps=N,ms=round(5*i/N,5),group=name,gap_nm=(dx[l]-dx[h])*1e9))
    return rows
if __name__=="__main__":
    with (out/"results.csv").open() as f:
        ref={(r['group'],float(r['ms'])):float(r['gap_nm']) for r in csv.DictReader(f) if r['N']=='72'}
    rows=[]
    for M,N in [(128,1000),(256,2000),(512,4000)]:
        data=run(M,N)
        for r in data:
            r["FD_minus_Galerkin_nm"]=r["gap_nm"]-ref[(r["group"],r["ms"])]
        print(M,max(abs(r['FD_minus_Galerkin_nm']) for r in data))
        rows+=data
    write("crosscheck.csv",rows)
    assert max(abs(r["FD_minus_Galerkin_nm"]) for r in data)<.05

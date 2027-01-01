"""Illustration only. Certificate is independent of these integrations."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre
from scipy.optimize import brentq
import csv
from pathlib import Path
out=Path(__file__).resolve().parent
r=1.9/np.sqrt(6); d=.01904; chi=.1; q=4.365363490834583
ns=15200.; nf=88400.; F0=1-np.exp(-1.)
sf=r*r/1021.7582426484306
B=r*5.51/(1.5*6.2)
ck=sf*16/np.pi*4*np.pi*1e-7*np.pi**1.5*d*110200/B
def f(w):
    return sf*(-3/r-w/(2.44*1.9**2)+.5*np.sqrt(r/6.2)*(w/(w*w+(.01*r)**2)+w/(w*w+28*(.02*r)**2)-(.015*r)**2/w**3))
def k(w):
    z=w/d
    return ck*(.07*z*z+(.34-.07*z*z)*(.3*z if z<2 else np.exp(-1/z)))/w**2
u=brentq(f,.016,.017,xtol=1e-17)
def run(kind,p,init,n):
    L=48. if kind=='step' else .0001
    w=.017 if kind=='step' else .016507193
    x,bw=roots_legendre(4*n)
    x=(1+x)/2
    b=bw/2*w/(d*np.sqrt(np.pi))*np.exp(-(x*w/(2*d))**2)
    nu=np.pi*(np.arange(n)+.5)
    basis=np.cos(np.outer(x,nu))
    decay=chi*4*nu**2/w**2
    def src(y):
        return b*(-np.expm1(-np.exp(8*(basis@y))))
    def dyn(t,y):
        dep=src(y[:n])
        heat=-decay*y[:n]+(2*p*q/w)*(dep@basis)
        g=p*dep.sum()/F0
        j1,j2,dw=y[n:]
        return np.r_[heat,ns*(g-j1),nf*(j1-j2),f(w+dw)-k(w+dw)*j2]
    def solver(start,end,y):
        sol=solve_ivp(dyn,[start,end],y,method='Radau',rtol=3e-11,atol=2e-16,dense_output=True)
        assert sol.success
        return sol
    y0=np.zeros(n+3);y0[0]=init
    pre=solver(0,min(L,.01),y0)
    y=pre.y[:,-1]
    if kind=='step':
        # Stationary Picard iteration. Thermal transient negligible after 10 ms here.
        v=np.zeros(n)
        for i in range(12):v=(2*p*q/w)*(src(v)@basis)/decay
        j=p*src(v).sum()/F0
        assert abs(j-y[-2])<1e-13
    else:
        def after(t,Y):
            a,c,dw=Y
            return [-ns*a,nf*(a-c),f(w+dw)-k(w+dw)*c]
        post=solve_ivp(after,[L,.01],y[-3:],method='Radau',rtol=3e-11,atol=2e-16,dense_output=True)
        assert post.success
        y=post.y[:,-1];j=0.
    def rhs(t,Y):
        width=max(.00095,w+Y[0])
        return [f(width)-k(width)*(j if t<=L else 0)]
    def event(t,Y):return w+Y[0]-.001
    event.terminal=True
    event.direction=-1
    seg=[]
    for start,end in ([(.01,48.),(48.,85.)] if kind=='step' else [(.01,85.)]):
        # Endpoint included in next segment is handled with its right limit
        jc=j if end<=L else 0.
        def rate(t,Y):
            Z=max(.00095,w+Y[0])
            return [f(Z)-k(Z)*jc]
        s=solve_ivp(rate,[start,end],[y[-1]],events=event,rtol=1e-11,atol=1e-18,max_step=.1,dense_output=True,method='DOP853')
        assert s.success
        seg.append(s)
        if s.status:break
        y=s.y[:,-1]
    stop=s.t[-1] if s.status else None
    def pos(t):
        if stop and t>=stop:return .001
        if t<=min(.01,L):return w+pre.sol(t)[-1]
        if t<=.01:return w+post.sol(t)[-1]
        for g in seg:
            if t<=g.t[-1]:return w+g.sol(t)[0]
    return pos,stop,w,j
if __name__=="__main__":
    rows=[]
    for n in (32,96):
        for kind,p in [('step',.0084247385),('pulse',.095),('pulse',.1),('pulse',.102)]:
            for tag,h in [('cold',.00002),('hot',.009)]:
                pos,end,w,j=run(kind,p,h,n)
                print(n,kind,p,tag,'W(3ms)-W0 nm',round((pos(.003)-w)*1e9,6),'W(48s) mm',1000*pos(48.) if not end or end>=48 else None,'stop',end,'J',j,flush=True)
                ts=np.unique(np.r_[0,np.geomspace(1e-6,.01,100),.003,np.arange(1,851)/10,([end] if end else [])])
                for t in ts:
                    if end and t>end:continue
                    rows.append([n,kind,p,tag,t,pos(t)*1000,(pos(t)-w)*1e9,(pos(t)-u)*1e9,end])
    with open(out/'paths.csv','w',newline='') as h:
        a=csv.writer(h,lineterminator='\n');a.writerow(['n','kind','p','profile','time_s','width_mm','from_start_nm','from_root_nm','stop_s']);a.writerows(rows)

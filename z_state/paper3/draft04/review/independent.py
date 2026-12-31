"""Cross-check DRAFT04 with SI half-layer, lumped linear elements and a split tail.
No imported study modules. Run with Python 3, NumPy and SciPy, without -O.
"""
from pathlib import Path
from math import pi, exp, sqrt, log, expm1
import csv
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.sparse import diags, block_diag, csc_matrix
from scipy.special import ndtri, ndtr

base = Path(__file__).resolve().parents[1] / "original"
if not __debug__:
    raise RuntimeError("Assertions required")
rs, d, q = 1.9/sqrt(6), .01904, 4.365363490834583
H = rs**2/1021.7582426484306
F0 = 1-exp(-1)
def free(w):
    return H*(.5*sqrt(rs/6.2)*(1/(w+(.01*rs)**2/w)+1/(w+28*(.02*rs)**2/w)
                -(.015*rs)**2/w**3)-3/rs-w/(2.44*1.9**2))

def drive(w):
    y = w/d
    assert y < 2
    return H*64e-7*pi**1.5*d*110200/(5.51*rs/9.3)*(.102*y+.07*y*y-.021*y**3)/w**2

U = brentq(free,.016,.017,xtol=1e-18)
V = brentq(free,.05,.06,xtol=1e-18)
assert .01650698516 < U < .01650698517 and .05837333820 < V < .05837333821

def rows(name):
    with (base/name).open() as f:
        return list(csv.DictReader(f))

def simulate(n, rise, hot, scale, off, only_rise=False, residual=False):
    # Coordinate r in [0,W/2]. Two moving affine elements blocks.
    # Half the elements resolve the edge. Work in microseconds and nanometres.
    m = n//2
    layer = U/8
    vel = np.minimum(np.arange(n+1)/m,1.)/2
    def grid(w):
        return np.r_[np.linspace(0,w/2-layer,m+1),
                     w/2-layer+np.arange(1,m+1)*layer/m]
    w0 = U+off*1e-9
    x = grid(w0)[:-1]/w0
    if hot:
        k = pi*np.arange(1,96,2)
        initial = np.cos(np.outer(x,k)) @ (4*1.799*w0*np.exp(-1e-6*(k/w0)**2)/k**2)
    else:
        initial = .00002*np.cos(pi*x)
    y = np.r_[initial,0.,0.,off,0.]
    coeff = np.repeat([.1,.025],m)
    dx = np.diff(grid(w0))
    g = coeff/dx
    mass = (dx+np.r_[0.,dx[:-1]])/2
    # Frozen diffusion serves only as the Newton preconditioner.
    jac = diags([g[:-1]/mass[1:],-(g+np.r_[0.,g[:-1]])/mass,g[:-1]/mass[:-1]],[-1,0,1])
    J = block_diag((jac*1e-6,csc_matrix((4,4))),format="csc")
    peak = min(1,130/rise) if rise else 1
    commands = [(rise,0,peak),(max(130-rise,0),peak,peak),(rise,peak,0)] if rise else [(10,1,1),(10,0,0),(120,1,1)]
    for i,(length,start,end) in enumerate(commands):
        if not length:
            continue
        def rhs(t,z):
            j,current,offset,_ = z[-4:]
            w = U+offset*1e-9
            r = grid(w)
            dr = np.diff(r)
            speed = free(w)-drive(w)*current
            p = 1.98*scale*(start+(end-start)*t/length)
            temp = np.r_[z[:-4],0.]
            phi = np.exp(-(r/d)**2)*(-np.expm1(-np.exp(8*temp)))/(d*sqrt(pi))
            absorption = (phi[1:]+phi[:-1])@dr
            # Weak form including moving-node term integrated against hat functions.
            flux = coeff*np.diff(temp)/dr
            dl = np.r_[0.,dr[:-1]]
            grad = np.diff(temp)/dr
            left = np.r_[0.,grad[:-1]*dl[1:]*(vel[:-2]+2*vel[1:-1])]
            right = grad*dr*(2*vel[:-1]+vel[1:])
            transport = speed*(left+right)/6
            rate = 2*(np.diff(np.r_[0.,flux])+transport)/(dr+dl)+p*q*phi[:-1]
            return np.r_[rate*1e-6,.0152*(p*absorption/F0-j),.0884*(j-current),
                         1000*speed,100*absorption*p/(1.98*scale) if i==0 else 0.]
        sol = solve_ivp(rhs,(0,length),y,method="BDF",jac=J,rtol=2e-10,
                        atol=np.r_[np.full(n,1e-13),1e-13,1e-13,1e-8,1e-11],max_step=2.)
        assert sol.success
        y = sol.y[:,-1]
        if only_rise:
            return y[-1]*2/(peak*rise)
    # Exact post-command cascade, explicit scalar integration of width.
    j,c,offset,_ = y[-4:]
    def tail(t,z):
        w = U+z[0]*1e-9
        curr = c*exp(-.0884*t)+j*.0884/(.0884-.0152)*(exp(-.0152*t)-exp(-.0884*t))
        return [1000*(free(w)-drive(w)*curr)]
    sol = solve_ivp(tail,(0,3000),[offset],method="DOP853",rtol=1e-12,atol=1e-10)
    assert sol.success
    if residual:
        return sol.y[0,-1]
    end = U+sol.y[0,-1]*1e-9
    assert end < U
    free_time = quad(lambda w: -1/free(w),.001,end,epsabs=1e-9,epsrel=1e-10)[0]
    return free_time+1e-6*(3000+sum(c[0] for c in commands))

def audit():
    print("U, V (m)",U,V)
    # Boundary test with g = cos(pi x/2), E=1 and chi=1.
    t=.2
    M=lambda t: 2/pi*exp(-pi*pi*t/4)
    diff=(M(t+1e-6)-M(t-1e-6))/2e-6
    exact=-pi/2*exp(-pi*pi*t/4)
    assert abs(diff-exact)<1e-9
    print("S21 boundary test: derivative, corrected formula, printed RHS",diff,exact,0)
    for a,b,h,s in [(29.195,30.16,29.677,.23),(29.213,30.169,29.69,.225)]:
        print("S20/S21 worst error ceiling",ndtr((a+.1-h)/s),ndtr((h+.1-b)/s))
        assert max(ndtr((a+.1-h)/s),ndtr((h+.1-b)/s))<.05
    needed = .2+.45*ndtri(.95)
    print("S22 required separation (pp)",needed)
    data = rows("S22/extra.csv")
    times = rows("checks/time.csv")
    assert len(data)==36 and len(times)==28
    for rise in [100,300,1000]:
        for method in ["FV","FD"]:
            sample=[r for r in data if int(r["R"])==int(r["fall"])==rise and r["method"]==method]
            assert sorted(float(r["scale"]) for r in sample)==[.99,1.,1.01]
            a=max(float(r["cold_pp"]) for r in sample)
            b=min(float(r["hot_pp"]) for r in sample)
            gap=b-a
            assert gap<needed
            print("rise/us, scheme, gap/pp, threshold, worst risk, max sigma/pp",rise,method,gap,
                  (a+b)/2,ndtr((.2-gap)/.45),(gap-.2)/(2*ndtri(.95)))
            if rise==100 and method=="FV":
                for n in (96,192,384):
                    off=float(sample[0]["off_nm"])
                    est=simulate(n,rise,True,.99,off,True)-simulate(n,rise,False,1.01,off,True)
                    print("independent FE: N, gap/pp, shortfall/pp",n,est,needed-est)
                    assert abs(est-gap)<.0002 and est<needed
    for rise in [0,100,300,1000]:
        roots=[]
        for hot in (False,True):
            x=5500.
            for _ in range(7):
                res=simulate(192,rise,hot,.99 if hot else 1.01,x,residual=True)
                if abs(res)<1e-5:
                    break
                x-=res
            assert abs(res)<1e-5
            roots.append(x)
        refgap,=[float(r["gap_nm"]) for r in rows("S22/data.csv")
                 if r["core"]=="0.1" and int(r["R_us"])==rise
                 and r["N"]=="192" and r["method"]=="FV"]
        print("independent FE: rise/us, roots/nm, gap/nm, gap deviation/nm",rise,
              *roots,roots[1]-roots[0],roots[1]-roots[0]-refgap)
        assert abs(roots[1]-roots[0]-refgap)<.01
        ref,=[r for r in times if r["mesh"]=="384" and int(r["R"])==rise]
        cold,hot=[simulate(192,rise,h,1.,3000) for h in (False,True)]
        dt=(cold-hot)*1000
        print("independent FE: rise/us, cold/s, hot/s, shift/ms, shift deviation/us",
              rise,cold,hot,dt,(dt-float(ref["diff_ms"]))*1000)
        assert abs(dt-float(ref["diff_ms"]))<.005
        assert max(abs(cold-float(ref["cold_s"])),abs(hot-float(ref["hot_s"])))<.0001
    print("PASS")
if __name__=="__main__":
    audit()

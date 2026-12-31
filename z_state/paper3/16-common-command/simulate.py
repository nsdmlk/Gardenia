"""Moving-grid consistency check, not the existence proof. Units mm, ms."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "13-rho"))
import moving_check as m

U = brentq(m.free_speed, 16.50, 16.52, xtol=1e-14)
FAST, SLOW = m.FAST, m.SLOW


def prepare(n, eps, tol):
    x = np.arange(n + 1) / n
    c = np.cos(np.pi * x / 2)
    perturbation = 2*c + 3*np.cos(1.5*np.pi*x) - 5*np.cos(2.5*np.pi*x)
    # Store W-U in micrometres to avoid large relative error near the root.
    initial = np.r_[.009*(c+eps*perturbation)[:-1], 3., 0., 0., 0.]
    low = np.r_[np.ones(n-1), np.zeros(4)]
    high = low.copy()
    high[0] = 2
    jac = diags((low, np.r_[-2*np.ones(n), np.zeros(4)], high), (-1, 0, 1),
                format='csc') * (400*n*n/U**2)
    jac += diags(np.r_[np.zeros(n+1), -FAST, -SLOW, 0.], format='csc')

    def step(state, dt, p):
        def rhs(t, y):
            w = U + y[-4]/1000
            current = (FAST*y[-2]-SLOW*y[-3])/(FAST-SLOW)
            k = 1000*m.PREFACTOR*(.102/w + .07/30 - .021*w/900)*np.exp(-1/36)
            dw = m.free_speed(w) - k*current
            temp = np.empty(n+2)
            temp[0], temp[1:-1], temp[-1] = y[1], y[:-4], 0.
            dy = np.empty_like(y)
            dy[:-4] = (400*n*n/w**2)*(temp[2:]+temp[:-2]-2*temp[1:-1])
            dy[:-4] += (dw/w)*x[:-1]*n/2*(temp[2:]-temp[:-2])
            source = 0.
            if p:
                s = w*x/2
                g = (np.exp(-((s-5)/30)**2)+np.exp(-((s+5)/30)**2))/2
                response = g*(1-np.exp(-np.exp(8*temp[1:])))
                dy[:-4] += p*4.365363490834583/(30*np.sqrt(np.pi))*response[:-1]
                area = w/(30*np.sqrt(np.pi)*n)*(response[1:-1].sum()
                                               + (response[0]+response[-1])/2)
                source = p*area/m.F0
            dy[-4:] = (1000*dw, FAST*(source-y[-3]), SLOW*(source-y[-2]),
                       9500*area if p == .095 else 0.)
            return dy

        sol = solve_ivp(rhs, (0, dt), state, method="BDF", jac=jac, rtol=tol,
                        atol=tol*np.r_[np.full(n, 1e-5), .01, 1e-5, 1e-5, .01])
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y[:, -1].copy()

    y = initial
    obs = []
    for dt in (1.298, 48-1.298, 1.):
        y[-1] = 0
        y = step(y, .01, .095)
        obs.append(y[-1])
        y = step(y, dt-.01, 0.)
    def final(length, power=1.9):
        return step(step(y, length, power), 3-length, 0.)[-4]
    return np.array(obs), y[-4], final


def compute(n, tol):
    a, wa, fa = prepare(n, .0006, tol)
    b, wb, fb = prepare(n, 0., tol)
    # Locate the zero of W(52)-U, not the infinite-time separatrix.
    la, lb = [brentq(f, .08, .2, xtol=1e-14) for f in (fa, fb)]
    mid = (la+lb)/2
    val = np.array([fa(mid), fb(mid)])
    print("cells", n, "rtol", tol, flush=True)
    print("Y_A", a, "Y_B", b, "half max diff (pp)", abs(a-b).max()/2)
    print("W_B-W_A at 49 (pm)", (wb-wa)*1e6)
    print("roots (us)", la*1000, lb*1000, "gap (ps)", (lb-la)*1e9)
    print("midpoint (us)", mid*1000, "offsets at 52 (pm)", val*1e6)
    assert max(abs(a-b)) < .2 and la < lb and val[0] < 0 < val[1]
    if n == 512:
        for rel in (.99, 1.01):
            shifted = np.array([f(mid, 1.9*rel) for f in (fa, fb)])
            print("power factor", rel, "offsets at 52 (nm)", shifted*1000)
            assert np.all(shifted*(1-rel) > 0)
    return np.array([la, lb]), (val[1]-val[0])*1e6


if __name__ == "__main__":
    np.set_printoptions(precision=12)
    results = [compute(n, tol) for n, tol in
               [(128, 2e-10), (256, 2e-10), (512, 2e-10), (512, 2e-11), (1024, 2e-11)]]
    roots = (4*results[-1][0]-results[-2][0])/3
    print("Richardson estimate (us)", roots*1000, "gap (ps)", np.diff(roots)*1e9)
    assert abs(results[-1][1]-results[-2][1]) < .001
    print("PASS")

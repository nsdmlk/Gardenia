"""Delay scan on a moving slab. Units mm, ms and relative power."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "13-rho"))
import moving_check as m

U = brentq(m.free_speed, 16.50, 16.52, xtol=1e-14)
TAU = (U+.003)**2/(100*np.pi**2)
FAST, SLOW = m.FAST, m.SLOW
K0 = 1000*m.PREFACTOR*np.exp(-1/36)
Q = 4.365363490834583/(30*np.sqrt(np.pi))


def width_rhs(z, fast, slow):
    w = U + z/1000
    j = (FAST*slow-SLOW*fast)/(FAST-SLOW)
    return 1000*(m.free_speed(w)-K0*(.102/w+.07/30-.021*w/900)*j)


def run_case(n, tol, kind, times, *, profile=None, power=1.9, nominal_only=False):
    x = np.arange(n+1)/n
    c = np.cos(np.pi*x/2)
    if kind == "shape":
        c = c+.0006*(2*c+3*np.cos(1.5*np.pi*x)-5*np.cos(2.5*np.pi*x))
    theta = (.00002 if kind=="cold" else .009)*c if profile is None else profile(x)
    initial = np.r_[theta[:-1], 3., 0., 0.]
    low = np.r_[np.ones(n-1), np.zeros(3)]
    high = low.copy()
    high[0] = 2
    jac = diags((low, np.r_[-2*np.ones(n), np.zeros(3)], high), (-1,0,1),
                format='csc')*(400*n*n/U**2)
    jac += diags(np.r_[np.zeros(n+1), -FAST, -SLOW], format='csc')

    def step(state, duration, p, sample=None):
        def rhs(t, y):
            z, fast, slow = y[-3:]
            w = U + z/1000
            dz = width_rhs(z, fast, slow)
            u = np.empty(n+2)
            u[0], u[1:-1], u[-1] = y[1], y[:-3], 0.
            dy = np.empty_like(y)
            dy[:-3] = (400*n*n/w**2)*(u[2:]+u[:-2]-2*u[1:-1])
            dy[:-3] += (dz/(1000*w))*x[:-1]*n/2*(u[2:]-u[:-2])
            source = 0.
            if p:
                s = w*x/2
                g = (np.exp(-((s-5)/30)**2)+np.exp(-((s+5)/30)**2))/2
                response = g*(1-np.exp(-np.exp(8*u[1:])))
                dy[:-3] += p*Q*response[:-1]
                area = w/(30*np.sqrt(np.pi)*n)*(response[1:-1].sum()
                                                 +(response[0]+response[-1])/2)
                source = p*area/m.F0
            dy[-3:] = (dz, FAST*(source-fast), SLOW*(source-slow))
            return dy
        sol = solve_ivp(rhs, (0,duration), state, method="BDF", jac=jac, rtol=tol,
                        atol=tol*np.r_[np.full(n, 1e-5), .01, 1e-5, 1e-5],
                        t_eval=sample)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y

    def finish(state, length, power):
        z, f, s = step(state, length, power)[:, -1][-3:]
        # With power off the two filter states are known exactly.
        def tail(t, y):
            return [width_rhs(y[0], f*np.exp(-FAST*t), s*np.exp(-SLOW*t))]
        sol = solve_ivp(tail, (0,3-length), [z], method="DOP853",
                        atol=tol*.01, rtol=tol)
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y[0,-1]

    sequence = (step(initial, times[-1]*TAU, 0., times*TAU)
                if times[-1] > 0 else initial[:,None])
    assert np.max(np.abs(sequence[-2:])) < 1e-13
    data = []
    for delay, y in zip(times, sequence.T):
        def threshold(mult):
            def value(length):
                return finish(y, length, power*mult)
            # Quasi-Newton updates followed by a secant correction.
            left = .135/mult
            vl = value(left)
            right = left + vl/(23*mult)
            for _ in range(6):
                vr = value(right)
                if abs(vr) < 2e-12:
                    return right
                left, right, vl = right, right-vr*(right-left)/(vr-vl), vr
            raise ArithmeticError((kind,delay,mult,vr))
        nominal = threshold(1.)
        adverse = (threshold(1.01 if kind=="cold" else .99)
                   if not nominal_only and kind!="shape" else None)
        data.append((nominal, adverse, y[-3]))
    return data


def scan(n, tol, times):
    data = {}
    for kind in ("cold", "hot", "shape"):
        data[kind] = run_case(n, tol, kind, times)
        print("solved", n, kind, flush=True)
    rows = []
    for i, t in enumerate(times):
        cold, cplus, wc = data["cold"][i]
        hot, hminus, wh = data["hot"][i]
        shape, _, ws = data["shape"][i]
        assert max(abs(wc-wh), abs(ws-wh)) < 1.e-7
        assert .08 < hot < hminus < .20 and .08 < cplus < cold < .20
        rows.append(dict(cells=n, rtol=tol, ratio=t, delay_us=t*TAU*1000,
                         hot_us=hot*1000,cold_us=cold*1000, shape_us=shape*1000,
                         hot_minus1_us=hminus*1000, cold_plus1_us=cplus*1000,
                         gap_ns=(cold-hot)*1e6,robust_ns=(cplus-hminus)*1e6,
                         shape_gap_ps=(hot-shape)*1e9,
                         saving_pct=100*(cold-hot)/cold))
    return rows


if __name__ == "__main__":
    times = np.array([0.,.01,.025,.04,.05,.06,.07,.08,.10,.15,.25,.5,1.,2.,3.,5.,8.])
    print("tau (ms)",TAU,flush=True)
    rows = scan(96,2e-9,times)
    for row in rows:
        print("%.5f gap %.6f ns, robust %.6f ns, shape %.5f ps" % (
            row["ratio"],row["gap_ns"],row["robust_ns"], row["shape_gap_ps"]),flush=True)
    with (HERE/'scan.csv').open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("PASS")

"""Matched profile probe for the Gardenia MRE. This is a synthetic sensitivity study.

Run from the repository root with the project environment. No source edits or
external data downloads. Output units are SI unless indicated by the field name.
"""
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import csv
import sys

import numpy as np
import yaml
from scipy.integrate import quad, solve_ivp
from scipy.linalg import null_space

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from gardenia.physics.mre import MagneticIsland, MREParameters  # noqa: E402

CONFIG = yaml.safe_load((ROOT / 'configs/mre_pair.yaml').read_text())
PAR = MREParameters(**CONFIG['physics'])
STOP = CONFIG['solver']['w_stop_m']
with (ROOT / 'src/gardenia/data/table2.csv').open() as stream:
    DATA = list(csv.DictReader(stream))
WIDTHS = sorted({float(row['w0_m']) for row in DATA})
CHANNELS = [s + str(i) for s in 'AB' for i in range(3)]
AMP = 0.15
MODES = 6
CHI = (0.001, 0.01, 0.1, 0.3, 1.0)


def model(ch):
    return MagneticIsland(PAR, ch[0], int(ch[1]) * .01)


def integrate_width(fun, lo, hi, ch):
    cut = model(ch).breakpoint
    return quad(fun, lo, hi, points=[cut] if lo < cut < hi else [],
                epsabs=3e-13, epsrel=3e-13, limit=150)[0]


# Same one-point time-scale convention as in Gardenia Cycle 1.
CAL = next(float(r['tA_pub_seconds']) for r in DATA
           if float(r['w0_m']) == .1247 and
           float(r['offset_m']) == float(r['delay_seconds']) == 0.)
TAU = CAL / integrate_width(lambda w: -1/model('A0')(0, w), STOP, .1247, 'A0')
PREF = PAR.rs**2/TAU * np.sqrt(PAR.epsilon) * PAR.beta_p * (PAR.lq/PAR.lp)


def coupling(w):
    """Sensitivity scale: the first positive term in the working bootstrap law."""
    return PREF*w/(w*w + (.01*PAR.rs)**2)


def speed(m, w):
    return -m(0., float(w))/TAU


@lru_cache(None)
def baseline(ch, w):
    m = model(ch)
    return integrate_width(lambda v: 1/speed(m, v), STOP, w, ch)


def moments(n, kernel='helical'):
    """Map cosine coefficients of a radial deficit to diagnostic moments.

    x = sin(theta) removes square roots from endpoint quadrature.
    """
    def coeff(j, kind):
        def integrand(t):
            x, c = np.sin(t), np.cos(t)
            k = {'area': np.pi/2-t, 'helical': 3*x*c,
                 'tapered': 5*x*c**3, 'centre': 1.5*c*c}[kind]
            return k*np.cos(j*np.pi*x)*c
        return quad(integrand, 0, np.pi/2, epsabs=1e-13, epsrel=1e-13)[0]
    a, k = (np.array([coeff(j, kind) for j in range(1, n+1)])
            for kind in ('area', kernel))
    return a, k, k / np.arange(1, n+1)**2


def restricted(v, constraints):
    """Projection orthogonal to all matched observations."""
    basis = null_space(np.stack(constraints))
    return basis @ (basis.T @ v)


def witness(v, constraints, amp=AMP):
    u = restricted(v, constraints)
    if np.linalg.norm(u) < 1e-13:
        raise ValueError('No resolvable direction')
    return amp*u/np.linalg.norm(u)


@dataclass
class Run:
    delta: float
    clock: float
    width: float
    check: float
    tail: float


def run(ch, w0, chi, modes, *, gamma=1., end=36., tight=False, method='DOP853'):
    """Advance in diffusion clock s until the threshold or negligible memory.

    modes[n-1] = k_n b_n. Integrate the event shift itself and also compare
    elapsed time plus residual quadrature to the original scalar travel time.
    """
    m = model(ch)
    tau = w0**2/(4*np.pi**2*chi)
    n2 = np.arange(1., len(modes)+1)**2

    def rhs(s, y):
        w = max(y[0], STOP)
        v = speed(m, w)
        if v <= 0:
            raise ValueError('No monotone baseline')
        force = gamma*coupling(w)*np.dot(modes, np.exp(-n2*s))
        if force >= v:
            raise ValueError('Shrinking branch required for this implementation')
        dt = tau*(w/w0)**2
        return [dt*(-v+force), dt, dt*force/v]

    # Restart at the jump in the ECCD efficiency. The same clock and
    # accumulated times pass through it. No run extrapolates below STOP.
    s = 0.
    y = np.array([w0, 0., 0.])
    for target in [w for w in (m.breakpoint, STOP) if w < w0]:
        def event(t, y):
            return y[0] - target
        event.terminal = True
        event.direction = -1
        sol = solve_ivp(rhs, (s, end), y, method=method,
                        rtol=2e-12 if tight else 2e-10,
                        atol=np.array([3e-15, 1e-13, 1e-16])*(.1 if tight else 1),
                        max_step=.07 if tight else .35, events=event)
        if not sol.success:
            raise ArithmeticError(sol.message)
        y = sol.y[:, -1]
        s = sol.t[-1]
        if not sol.t_events[0].size:
            break
        y[0] = target
        if s >= end:
            break
    # Residual in the clock integral in units of tau * sup(C/V)*abs(gamma).
    tail = 0. if y[0] == STOP else (abs(modes)*np.exp(-n2*s)/n2).sum()
    other = y[1] + baseline(ch, y[0]) - baseline(ch, w0)
    return Run(y[2], s, y[0], other, tail)


def linear_weights(ch, w0, chi, n):
    """First variation of arrival time along the unperturbed trajectory."""
    tau = w0*w0/(4*np.pi**2*chi)
    m = model(ch)
    n2 = np.arange(1., n+1)**2

    def rhs(s, y):
        w = max(y[0], STOP)
        v = speed(m, w)
        dt = tau*(w/w0)**2
        return np.r_[-v*dt, dt*coupling(w)/v*np.exp(-n2*s)]

    s, y = 0., np.r_[w0, np.zeros(n)]
    for target in [w for w in (m.breakpoint, STOP) if w < w0]:
        def event(t, y):
            return y[0]-target
        event.terminal = True
        sol = solve_ivp(rhs, (s, 36.), y, method='DOP853', events=event,
                        rtol=3e-11, atol=1e-15, max_step=.5)
        if not sol.success:
            raise ArithmeticError(sol.message)
        y, s = sol.y[:, -1], sol.t[-1]
        if not sol.t_events[0].size or s >= 36.:
            break
        y[0] = target
    return y[1:]


def write(name, rows):
    with (HERE/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def sweep():
    a, k, z = moments(MODES)
    b = witness(z, [a, k])
    print('tau_r, b, area, Q, Z', TAU, b, a@b, k@b, z@b, flush=True)
    assert sum(abs(b)) < .5
    rows = []
    for chi in CHI:
        for w0 in WIDTHS:
            for ch in CHANNELS:
                tau = w0*w0/(4*np.pi**2*chi)
                H = coupling(w0)/speed(model(ch), w0)
                plus = run(ch, w0, chi, b*k)
                minus = run(ch, w0, chi, -b*k)
                rows.append(dict(chi_m2_s=chi, width_mm=round(1000*w0, 4),
                                 channel=ch, tau1_s=tau, reference_s=baseline(ch, w0),
                                 predicted_us=1e6*tau*H*(z@b),
                                 plus_us=1e6*plus.delta, minus_us=1e6*minus.delta,
                                 gap_us=1e6*(plus.delta-minus.delta),
                                 max_check_ns=1e9*max(abs(plus.delta-plus.check),
                                                      abs(minus.delta-minus.check)),
                                 tail_factor_s=tau*max(plus.tail, minus.tail)))
        sub = rows[-60:]
        print('chi', chi, 'gap (us) min median max',np.percentile(
            [r['gap_us'] for r in sub],[0,50,100]),'max error %',
            max(abs(r['predicted_us']*2/r['gap_us']-1)*100 for r in sub),
            'max check ns', max(r['max_check_ns'] for r in sub), flush=True)
    write('sweep.csv', rows)
    write('profile.csv', [dict(n=i+1, area=a[i], helical=k[i], Z_weight=z[i],
                                b=b[i]) for i in range(MODES)])


if __name__ == '__main__':
    sweep()

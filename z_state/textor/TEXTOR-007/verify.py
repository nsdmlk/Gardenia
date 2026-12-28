"""Independent forward checks. Run after dmax.py. No changes to TEXTOR-006."""
import csv
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags
from dmax import (SRC, HERE, W, D0, LAG, KAPPA, BETA, edges, elementary, series,
                  envelope, grids, write, curve)


def read(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def regenerate():
    with tempfile.TemporaryDirectory() as td:
        for name in ('wider.csv', 'conservative.csv'):
            shutil.copyfile(SRC / name, Path(td) / name)
        subprocess.run([sys.executable, '-B', SRC / 'independent.py'], cwd=td,
                       check=True, stdout=subprocess.PIPE)
        np.testing.assert_array_equal(
            np.loadtxt(Path(td) / 'envelope.csv', delimiter=',', skiprows=1),
            np.loadtxt(SRC / 'envelope.csv', delimiter=',', skiprows=1))


def verify_analytic(c):
    # Method of steps for deficit. No special gamma functions here.
    def history(x):
        return np.ones(1)

    err = 0.
    for n in range(1, 51):
        a, b = n * LAG, (n + 1) * LAG
        sol = solve_ivp(lambda s, y: -y + BETA * history(s-LAG), (a, b), history(a),
                        dense_output=True, method='DOP853', rtol=1e-12, atol=1e-14)
        assert sol.success
        history = sol.sol
        t = np.linspace(a, b, 61)
        predicted = np.array([series(x) for x in t])
        err = max(err, np.max(np.abs(1 - history(t)[0] - predicted)))
        assert np.all(predicted + 1e-13 >= elementary(t))
    assert err < 1e-10 and abs(KAPPA + BETA * np.exp(KAPPA*LAG) - 1) < 1e-14
    # First strict failure past a plateau, no usable age, no crossing, width scaling.
    dummy = np.array([0., 0.4, 0.4, 0.75])
    ex, tb, k = edges([0, 10, 10, 10], [.2, .4, .75, 1], dummy)
    assert list(k) == [-1, 3, -1, -1] and np.isinf(tb[[0, 2, 3]]).all()
    assert np.isinf(ex[[0, 3]]).all() and np.isfinite(ex[2])
    np.testing.assert_allclose(edges(10, .4, dummy, W/2)[:2], [ex[1]/4, tb[1]/4])
    for row in read(HERE / 'fixed_pairs.csv'):
        scale = np.pi**2 * (float(row['t_ms'])-2) / (1000 * W**2)
        assert abs(series(scale * float(row['D_series'])) - float(row['r'])) < 1e-12
        assert abs(elementary(scale * float(row['D_exp'])) - float(row['r'])) < 1e-12
        assert c[int(row['k'])-1] <= float(row['r']) < c[int(row['k'])]
    print(f'Delay equation vs Erlang sum: maximum absolute difference {err:.3g}')


def forward(c):
    old = {(r['file'], float(r['shift_ms']), float(r['phase_ms'])): r
           for r in read(SRC / 'pairs.csv') if r['curve'] == 'new'}
    rows = read(HERE / 'grids.csv')
    assert len(rows) == 3200 and len(old) == 1600
    worst = 0.
    for index, (name, shift, phase, t, R) in enumerate(grids()):
        key = (name, shift, phase/1000)
        i, j = np.triu_indices(len(t), 1)
        assert np.all(t[j] - t[i] >= 2000)
        # Compute forward in seconds, with physical diffusion time. No inverse or searchsorted.
        age = (t[i] - 2000) * 1e-6
        def fraction(d):
            s = age / (W**2 / (np.pi**2 * d))
            return c[np.minimum((1000 * s).astype(int), len(c)-1)]
        base = fraction(D0)
        eps = max(0., np.max((base * R[j] - R[i]) / (1 + base))) * 100
        assert abs(eps - float(old[key]['eps_pp'])) < 1e-11
        for m, mode in enumerate(('rise', 'both')):
            row = rows[2 * index + m]
            assert (row['source'], float(row['shift_ms']), float(row['phase_ms'])) == key
            assert row['mode'] == mode
            if m == 0:
                assert abs(float(row['min_channel_pct_D0']) - float(old[key]['min_channel_error_pct'])) < 1e-11
            def passes(f):
                return np.all(f * R[j] <= R[i]) and (not m or np.all(f * R[i] <= R[j]))
            lo, hi = 0., D0
            assert not passes(base)
            for _ in range(43):
                mid = (lo + hi)/2
                if passes(fraction(mid)):
                    lo = mid
                else:
                    hi = mid
            d = float(row['D_tab'])
            worst = max(worst, abs(d - (lo + hi) / 2))
            assert passes(fraction(d - 1e-8)) and not passes(fraction(d + 1e-8))
            a = float(row['D_exp'])
            assert a < D0 and d < a
            assert passes(elementary(age * np.pi**2 * (a - 1e-8)/W**2))
            assert not passes(elementary(age * np.pi**2 * (a + 1e-8)/W**2))
    assert worst < 1e-11
    for case in read(HERE / 'sensitivity.csv'):
        count = sum(r['source'] == case['source'] and r['mode'] == 'both' and
                    float(r['min_channel_pct_D0']) > float(case['channel_pct']) for r in rows)
        assert count == int(case['D0_excluded'])
    print(f'1600 legacy grids matched. 3200 inverse edges vs forward bisection: max error {worst:.3g} m²/s')


def verify_timing(c):
    rows = read(HERE / 'timing.csv')
    discrete = read(HERE / 'summary.csv')
    assert len(rows) == 16
    for rec in rows:
        name, mode, method = rec['source'], rec['mode'], rec['method']
        phase, shift = float(rec['phase_ms']), float(rec['shift_ms'])
        delta = float(rec['channel_pct']) / 100
        lo, hi = float(rec['lower']), float(rec['upper'])
        assert 0 <= phase < 2 and -1 <= shift <= 2 and 0 <= hi - lo < .003
        # Recreate every witness using the original frame restrictions.
        t = np.arange(2., 20., 2.) + phase
        t = t[(t <= 19) & (t + shift <= 20)]
        R = 1 + np.interp(t + shift, *curve(name))
        i, j = np.triu_indices(len(t), 1)
        r = R[i] / R[j]
        if mode == 'both':
            r = np.minimum(r, 1/r)
        r *= ((1 + delta)/(1 - delta))**2
        def passes(d):
            s = np.pi**2 * d * (t[i]-2) / (1000*W**2)
            f = elementary(s) if method == 'exp' else c[np.minimum((s*1000).astype(int), len(c)-1)]
            return np.all(f <= r)
        assert passes(lo - 1e-8) and not passes(lo + 1e-8)
        if delta == 0:
            assert hi >= max(float(r[method+'_max']) for r in discrete
                             if r['source'] == name and r['mode'] == mode)
        if method == 'tab':
            assert (hi < D0 if delta <= .002 else lo > D0)
    print('16 continuous-timing witnesses checked against the original frame rules')


def heat(c, n, width, d, shift):
    # Full Dirichlet slab in physical seconds, finite differences and implicit BDF.
    dx = width/n
    x = (np.arange(1, n) - n/2)*dx
    lap = diags([1., -2., 1.], [-1, 0, 1], shape=(n-1, n-1), format='csc') * (d/dx**2)
    b = (
        np.exp(-((x-shift)/.01904)**2) + np.exp(-((x+shift)/.01904)**2))/2
    src = b * 4.365363490834535 / (np.sqrt(np.pi)*.01904)
    def rhs(t, u):
        return lap @ u - src * np.expm1(-np.exp(8*u))
    tau = width**2 / (np.pi**2*d)
    s = np.array([.5, 1., 2., 4., 6., 8., 10., 11.9])
    result = solve_ivp(rhs, (0, 60*tau), np.zeros(n-1), method='BDF', jac_sparsity=lap,
                       t_eval=np.r_[s, 40, 60]*tau, rtol=2e-10, atol=1e-13)
    assert result.success
    U = result.y[:, -1]
    assert U.min() > 0
    change = np.max(np.abs(result.y[:, -2]/U-1))
    frac = result.y[:, :-2]/U[:, None]
    assert change < 1e-8
    tab = c[np.rint(1000*s).astype(int)]
    gaps = [np.min(frac-bound) for bound in (elementary(s), [series(v) for v in s], tab)]
    assert min(gaps) > 0
    return dict(n=n, W_m=width, D=d, shift_m=shift, late_relative_change=change,
                gap_exp=gaps[0], gap_series=gaps[1], gap_tab=gaps[2], center_at_2tau=frac[n//2-1, 2])


if __name__ == '__main__':
    regenerate()
    env = envelope()
    verify_analytic(env)
    forward(env)
    verify_timing(env)
    cases = []
    for d in (.65, 1., D0):
        for w, shift in ((.125, 0.), (.10, .03)):
            for n in (128, 256):
                cases.append(heat(env, n, w, d, shift))
    write('heat_check.csv', cases)
    print('12 PDE solves. Smallest tabulated slack:', min(r['gap_tab'] for r in cases))
    print('Max centre difference at 2 tau:', max(abs(a['center_at_2tau']-b['center_at_2tau'])
                                                for a, b in zip(cases[::2], cases[1::2])))

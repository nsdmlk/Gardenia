"""Invert necessary TEXTOR heating inequalities. SI units except named ms/us columns."""
from pathlib import Path
import csv
from math import pi, log, exp
import numpy as np
from scipy.optimize import brentq
from scipy.special import gammainc

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / 'TEXTOR-006'
W = 0.125
D0 = 0.1247**2 / (pi**2 * 0.001)
LAG = log(4 / pi)
BETA = exp(-1)
KAPPA = brentq(lambda x: x + BETA * exp(x * LAG) - 1, 0, 1, xtol=1e-15)
SOURCES = ('before', 'fig93_0')
SHIFTS = (-1, 0, 1, 2)
NOISE_PCT = (0, 0.1, 0.2, 0.3, 0.4, 0.5)


def envelope():
    data = np.genfromtxt(SRC / 'envelope.csv', delimiter=',', names=True)
    c = data['new']
    if not (np.array_equal(data['k'], np.arange(len(c))) and c[0] == 0
            and np.all(np.diff(c) >= 0) and c[-1] < 1):
        raise ValueError('Invalid monotone envelope')
    return c


def curve(name):
    x, y = np.loadtxt(SRC / (name + '.csv'), delimiter=',', skiprows=1).T[:2]
    if not (np.all(np.diff(x) > 0) and x[0] <= 0 and x[-1] >= 20 and np.all(y > -1)):
        raise ValueError('Invalid digitization')
    return x, y


def elementary(s):
    return -np.expm1(-KAPPA * np.maximum(0, np.asarray(s) - LAG))


def series(s):
    """Exact finite Erlang sum for the affine comparison equation, rounded to float."""
    n = np.arange(1, int(max(0, s) / LAG) + 1)
    return (1 - BETA) * np.dot(BETA**(n - 1), gammainc(n, np.maximum(0, s - n * LAG)))


def series_edge(age_ms, r):
    if age_ms <= 0 or r >= 1:
        return np.inf
    upper = LAG - np.log1p(-r) / KAPPA
    root = brentq(lambda s: series(s) - r, LAG, upper + 1e-8)
    return root * W**2 * 1000 / (pi**2 * age_ms)


def edges(age_ms, r, c, width=W):
    """Per-pair elementary bound (closed), table edge (open), first failing index."""
    age, ratio = np.broadcast_arrays(np.asarray(age_ms, float), np.asarray(r, float))
    if width <= 0 or not np.all(np.isfinite(age) & np.isfinite(ratio) & (ratio > 0)):
        raise ValueError('Expected positive finite ratios and width, finite ages')
    valid = (age > 0) & (ratio < 1)
    scale = width**2 / (pi**2 * np.where(valid, age, 1))
    analytic = np.where(valid, 1000 * scale * (LAG - np.log1p(-np.where(valid, ratio, 0)) / KAPPA), np.inf)
    k = np.searchsorted(c, ratio, side='right')
    active = valid & (k < len(c))
    return analytic, np.where(active, k * scale, np.inf), np.where(active, k, -1)


def grids():
    for name in SOURCES:
        x, y = curve(name)
        for shift in SHIFTS:
            for phase_us in range(0, 2000, 10):
                t = np.arange(2000 + phase_us, 19001, 2000)
                t = t[t + shift * 1000 <= 20000]
                R = 1 + np.interp((t + shift * 1000) / 1000, x, y)
                yield name, shift, phase_us, t, R


def grid_rows(c):
    for name, shift, phase, t, R in grids():
        i, j = np.triu_indices(len(t), 1)
        age = (t[i] - 2000) / 1000
        a, b = R[i], R[j]
        k0 = (t[i] - 2000) * 1247**2 // 1250**2
        base = c[np.minimum(k0, len(c) - 1)]
        for mode, r in [('rise', a/b), ('both', np.minimum(a, b) / np.maximum(a, b))]:
            analytic, table, k = edges(age, r, c)
            u, v = analytic.argmin(), table.argmin()
            err = 100 * np.tanh(np.log(max(1., np.max(base / r))) / 4)
            row = dict(source=name, shift_ms=shift, phase_ms=phase / 1000, mode=mode,
                       D_exp=analytic[u], exp_i_ms=t[i[u]]/1000, exp_j_ms=t[j[u]]/1000,
                       D_tab=table[v], tab_i_ms=t[i[v]]/1000, tab_j_ms=t[j[v]]/1000,
                       tab_direction='up' if a[v] < b[v] else 'down', k=int(k[v]),
                       min_channel_pct_D0=err)
            yield row


def fixed_rows(c):
    for name in SOURCES:
        x, y = curve(name)
        pick = np.flatnonzero((x >= 0) & (x <= 20))
        peak = pick[np.argmax(y[pick])]
        for t in (4, 6, 9, 12):
            assert x[peak] >= t + 2
            early = np.interp(t, x, y)
            r = (1 + early) / (1 + y[peak])
            analytic, table, k = edges(t - 2, r, c)
            yield dict(source=name, t_ms=t, peak_ms=x[peak], Y=early, P=y[peak],
                       r=r, D_exp=float(analytic), D_series=series_edge(t - 2, r),
                       D_tab=float(table), k=int(k))


def summary(rows):
    for name in SOURCES:
        for mode in ('rise', 'both'):
            for shift in SHIFTS:
                group = [r for r in rows if (r['source'], r['mode'], r['shift_ms']) == (name, mode, shift)]
                winner = max(group, key=lambda r: r['D_tab'])
                lo, mid, hi = np.percentile([r['D_tab'] for r in group], [0, 50, 100])
                yield dict(source=name, mode=mode, shift_ms=shift, grids=len(group),
                           tab_min=lo, tab_median=mid, tab_max=hi,
                           exp_max=max(r['D_exp'] for r in group),
                           phase_at_tab_max_ms=winner['phase_ms'],
                           tab_down_count=sum(r['tab_direction'] == 'down' for r in group),
                           min_channel_pct_D0=min(r['min_channel_pct_D0'] for r in group))


def sensitivity(c):
    # Per-pair necessary conditions only. Noise is a channel radius, not a standard deviation.
    for name in SOURCES:
        groups = [(t, R) for src, _, _, t, R in grids() if src == name]
        for pct in NOISE_PCT:
            delta = pct / 100
            limits = []
            for t, R in groups:
                i, j = np.triu_indices(len(t), 1)
                r = np.minimum(R[i], R[j]) / np.maximum(R[i], R[j])
                r *= ((1 + delta) / (1 - delta))**2
                ex, tb, _ = edges((t[i] - 2000)/1000, r, c)
                limits.append((ex.min(), tb.min()))
            limits = np.array(limits)
            yield dict(source=name, channel_pct=pct, grids=len(groups),
                       worst_combined=np.min(limits, axis=1).max(),
                       D0_excluded=int(np.sum((limits[:, 0] < D0) | (limits[:, 1] <= D0))))


def write(filename, rows):
    rows = list(rows)
    with (HERE / filename).open('w', newline='', encoding='utf-8') as f:
        out = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__ == '__main__':
    env = envelope()
    rows = list(grid_rows(env))
    write('grids.csv', rows)
    write('summary.csv', summary(rows))
    write('fixed_pairs.csv', fixed_rows(env))
    write('sensitivity.csv', sensitivity(env))
    print('D0, lag, kappa:', D0, LAG, KAPPA)
    for mode in ('rise', 'both'):
        subset = [r for r in rows if r['mode'] == mode]
        print(mode, 'max exp:', max(r['D_exp'] for r in subset),
              'max tab:', max(subset, key=lambda r: r['D_tab']))

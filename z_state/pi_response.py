"""Matched initial thermal balance vs ECCD width response.

Run .venv/bin/python -B z_state/pi_response.py --plot from project root.
Units are SI except the normalized current and output columns.
"""
import argparse
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from alpha_physics import (CHI, PROFILES, QREF, WIDTH, beam, fraction,
                           threshold, write)
from temperature_pair import FAST, OFF, SLOW, SOURCE_SCALE, probe
from startup import MagneticIsland

HERE = Path(__file__).resolve().parent
HORIZONS = np.array([.1, 1., 5.])*1e-3
REF = fraction(0.)


@lru_cache(None)
def grid(w, offset, n):
    x, weights = np.polynomial.legendre.leggauss(4*n)
    r = x*w/2
    modes = np.arange(1, 2*n, 2)
    basis = np.cos(np.outer(x*np.pi/2, modes))
    decay = CHI*(np.pi*modes/w)**2
    power_weight = w/2*weights*beam(r, offset)
    return basis, decay, power_weight


def run(w, offset, tag, pi, n=24, current='absorbed', refined=False):
    basis, decay, bw = grid(w, offset, n)
    on = MagneticIsland(probe.PAR, 'A', offset_m=offset)
    p = pi*threshold(w, offset, tag)/QREF
    y0 = np.zeros(n+4)
    y0[:3] = PROFILES[tag]
    cold = REF*np.sum(bw)
    # Absorption is integrated over the island. The separate Gaussian in the
    # Gardenia MRE models current alignment relative to the rational surface.
    def rhs(t, y):
        a = y[:n]
        j1, j2, dx, dx0 = y[n:]
        absorbed = bw * fraction(basis @ a)
        thermal = (2/w)*QREF*p*(absorbed @ basis)-decay*a
        absorbed_power = absorbed.sum()
        if current == 'absorbed':
            multiplier = absorbed_power/REF
        elif current == 'flat':
            multiplier = 1.
        elif current == 'normalized':
            multiplier = absorbed_power/cold
        else:
            raise ValueError(current)
        source = 1e6*SOURCE_SCALE*p*multiplier
        width = w + dx
        free = OFF(0., width)
        rate = (free + (j1+j2)*(on(0., width)-free))/probe.TAU
        return np.r_[thermal, -source-FAST*1e6*j1, source-SLOW*1e6*j2,
                     rate, OFF(0., w+dx0)/probe.TAU]

    pi_actual = 1 + rhs(0., y0)[0]/(decay[0]*y0[0])
    np.testing.assert_allclose(pi_actual, pi, atol=1e-11, rtol=0)
    sol = solve_ivp(rhs, (0., HORIZONS[-1]), y0, method='Radau' if refined else 'BDF',
                    rtol=1e-10 if refined else 2e-8, atol=1e-14 if refined else 1e-12,
                    t_eval=HORIZONS, max_step=5e-5 if refined else 1e-4)
    assert sol.success
    result = []
    for t, y in zip(sol.t, sol.y.T):
        a = y[:n]
        j1, j2, dx, dx0 = y[n:]
        gain = (dx0-dx)*1e6
        assert abs(dx/w)<.01 and abs(dx0/w)<.01
        assert (gain>0 and j1+j2>0) if p else abs(gain)<1e-7
        h = rhs(t, y)[0]
        result.append(dict(pi0=pi, actual_pi0=pi_actual, width_mm=w*1e3, offset_mm=offset*1e3,
                           profile=tag, current_model=current, power_rel=p,
                           horizon_ms=round(t*1e3, 3), gain_um=gain,
                           gain_per_power_um=gain/p if p else 0.,
                           fraction_of_width_pct=100*gain*1.e-6/w,
                           alignment=on.diagnostics(w)['overlap'],
                           pi_at_h=1+h/(decay[0]*a[0]), current_rel=j1+j2,
                           peak_theta=np.max(basis@a), width_change_pct=100*dx/w))
    return result


def experiment():
    rows, pairs, checks = [], [], []
    # A common power and width, with the same first-mode input/loss ratio.
    delta = brentq(lambda d: threshold(WIDTH, d, 'B') - QREF, 0., .02, xtol=1e-15)
    for pi, w, d, tag in product((.5, 1., 1.5), (.08, WIDTH, .16),
                                 (0., .01, .02), ('A', 'B')):
        rows.extend(run(w, d, tag, pi))
    for current, (d, tag) in product(('absorbed','flat','normalized'),
                                     ((0.,'A'),(delta,'B'))):
        case = run(WIDTH, d, tag, 1., current=current)
        np.testing.assert_allclose(case[0]['power_rel'], 1., rtol=0, atol=1e-12)
        pairs.extend(case)
    for w, d, tag, pi in [(.08, .02, 'B', 1.5), (.08, 0., 'A', 1.),
                           (WIDTH, 0., 'A', 1.), (WIDTH, delta, 'B', 1.),
                           (.16, .02, 'B', .5), (.16, 0., 'A', 1.5)]:
        coarse = run(w,d,tag,pi)
        fine = run(w,d,tag,pi, n=48, refined=True)
        for a,b in zip(coarse, fine):
            checks.append(dict(width_mm=w*1e3, offset_mm=d*1e3, profile=tag, pi0=pi,
                               horizon_ms=a['horizon_ms'], gain_um=a['gain_um'],
                               refined_um=b['gain_um'],
                               relative_error=abs(a['gain_um']/b['gain_um']-1)))
    run(WIDTH, 0., 'A', 0.)
    print("Maximum relative difference", max(r['relative_error'] for r in checks))
    print("Pair offset [mm]", delta*1000)
    print("Maximum peak", max(r['peak_theta'] for r in rows))
    print("Maximum width drift [%]", max(abs(r['width_change_pct']) for r in rows))
    for r in pairs:
        if r['horizon_ms']==1.:
            print(r)
    assert max(r['relative_error'] for r in checks)<.001
    write('pi_response.csv', rows)
    write('pi_matched_pair.csv', pairs)
    write('pi_refinement.csv', checks)
    return rows, pairs


def plot(rows, pairs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (ax, right) = plt.subplots(1, 2, figsize=(11.3, 4.35), layout="constrained")
    for panel in (ax, right):
        panel.spines[['top','right']].set_visible(False)
        panel.grid(axis='y', alpha=.2)
        panel.set_axisbelow(True)
        panel.set_ylabel('Дополнительное сжатие за 1 мс, мкм')
    ax.set_title('А   Разброс при одном тепловом балансе', loc='left', weight='bold')
    for i, (w, color) in enumerate(zip((80.,124.7,160.), ('#894a25','#145979','#188062'))):
        sub = [r for r in rows if r['width_mm']==w and r['horizon_ms']==1.]
        x = [r['pi0'] + (i-1)*.08 for r in sub]
        ax.scatter(x, [r['gain_um'] for r in sub], s=32, color=color, alpha=.8,
                   label=f'{w:g} мм'.replace('.',','))
    ax.set_xticks([.5,1.,1.5],['0,5','1','1,5'])
    ax.set_xlim(.28,1.72)
    ax.set_ylim(bottom=0)
    ax.set_xlabel('Начальное Πₚ   (группы разнесены для наглядности)')
    ax.legend(title='Ширина', frameon=False, loc='upper left')
    right.set_title('Б   Равные ширина, мощность и Πₚ = 1', loc='left', weight='bold')
    for tag, name, shift, color in [('A','A, по центру',-.18,'#145979'),
                                    ('B','B, сдвиг 9,245 мм',.18,'#b3592f')]:
        heights = [r['gain_um'] for r in pairs if r['profile']==tag and
                   r['horizon_ms']==1. and r['current_model']!='normalized']
        bars = right.bar(np.arange(2)+shift, heights, width=.34, color=color, label=name)
        right.bar_label(bars, labels=[f'{x:.3f}'.replace('.',',') for x in heights], padding=4)
    right.set_xticks([0,1],['Ток зависит\nот поглощения','Одинаковый ток\nв обеих ветвях'])
    right.set_ylim(0,6.5)
    right.legend(frameon=False, loc='upper center', ncols=2, fontsize=9)
    fig.savefig(HERE/'pi_response.png', dpi=155)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    rows, pairs = experiment()
    if args.plot:
        plot(rows, pairs)

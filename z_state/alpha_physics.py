"""Thermal power balance in a fixed magnetic-island slab. SI units, time in seconds.

Run .venv/bin/python -B z_state/alpha_physics.py --plot from the repository root.
"""
import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags

from temperature_pair import WIDTH, BEAM, MODES, PROFILES, Settings

HERE = Path(__file__).resolve().parent
CHI = WIDTH**2 / (np.pi**2 * .001)
CRITICAL = 1.8  # illustrative threshold for |d theta / dr| [1/m]
SENSITIVITY = Settings().sensitivity
DEPTH = Settings().depth
TIMES = np.array([0., .1, .5, 1.]) * .001
N = 96


def beam(r, delta):
    """Unit integral on the whole real line, averaged over +/- radii."""
    return (np.exp(-((r-delta)/BEAM)**2) + np.exp(-((r+delta)/BEAM)**2)) / (
        2 * BEAM * np.sqrt(np.pi))


def fraction(theta):
    return -np.expm1(-DEPTH * np.exp(SENSITIVITY * theta))


def initial(r, w, tag):
    return np.cos(np.outer(r, np.pi*MODES/w)) @ PROFILES[tag]


def overlap(w, delta, tag):
    x, weights = np.polynomial.legendre.leggauss(128)
    r = x * w/2
    return (w/2) * (weights @ (beam(r, delta) * fraction(initial(r, w, tag))
                              * np.cos(np.pi*r/w)))


def threshold(w, delta, tag):
    """Exact first-mode balance at switch-on, for constant diffusivity."""
    return np.pi**2 * CHI * PROFILES[tag][0] / (2*w*overlap(w, delta, tag))


QREF = threshold(WIDTH, 0., 'A')


def slab(w, delta, tag, q, stiffness, n=N, switch=False):
    """Finite volumes on [0,W/2], reflecting centre, fixed temperature at edge."""
    dr = w/(2*n)
    r = (np.arange(n)+.5)*dr
    b = beam(r, delta)
    u0 = initial(r, w, tag)
    mode = np.cos(np.pi*r/w)
    weight = (4*dr/w)*mode

    def balance(u):
        grad = np.empty(n+1)
        grad[0] = 0.
        grad[1:-1] = np.diff(u)/dr
        grad[-1] = -2*u[-1]/dr
        chi = CHI*(1 + stiffness*np.maximum(abs(grad)/CRITICAL-1, 0.))
        flux = -chi*grad
        transport = -np.diff(flux)/dr
        source = q*b*fraction(u)
        return transport, source, flux[-1], chi.max()

    def rhs(t, u):
        diff, heat, _, _ = balance(u)
        return diff + heat

    jac = diags([np.ones(n-1), np.ones(n), np.ones(n-1)], [-1, 0, 1], format='csc')
    sol = solve_ivp(rhs, (0., TIMES[-1]), u0, method='BDF', t_eval=TIMES,
                    rtol=2e-9, atol=2e-12, jac_sparsity=jac, max_step=.00002)
    assert sol.success and np.min(sol.y) > 0
    result = []
    for t, u in zip(sol.t, sol.y.T):
        diff, heat, outflow, maximum = balance(u)
        amplitude = weight @ u
        loss = -weight @ diff
        drive = weight @ heat
        assert loss > 0
        # Integrated slab energy and projected mode equations, including boundary loss.
        assert abs(2*dr*np.sum(rhs(t, u)) - (2*dr*heat.sum() - 2*outflow)) < 1.e-10
        assert abs(weight @ rhs(t, u) - (drive-loss)) < 1.e-10
        assert 0 <= 2*dr*heat.sum() <= q + 1.e-10
        if t == 0.:
            before = loss/amplitude
        lam = loss/amplitude
        net = (loss-drive)/amplitude
        result.append(dict(time_ms=round(t*1000, 3), a1=amplitude, peak=float(u.max()),
                           heat_s=drive, loss_s=loss, lambda_tr_s=lam, lambda_net_s=net,
                           alpha_tr=before/lam, alpha_app=before/net if net > 1e-6*before else '',
                           max_chi_ratio=maximum/CHI, absorbed_m_s=2*dr*heat.sum(),
                           outward_m_s=2*outflow))
    # Constant-coefficient discrete first eigenmode is exactly known.
    if stiffness == 0:
        rate = CHI * (2*np.sin(np.pi*dr/(2*w))/dr)**2
        np.testing.assert_allclose([v['lambda_tr_s'] for v in result], rate, rtol=1e-10)
        if q == 0:
            np.testing.assert_allclose(sol.y.T @ weight, PROFILES[tag][0]*np.exp(-rate*TIMES),
                                       atol=1e-9, rtol=1e-7)
    if not switch:
        return result

    # Two copies of the state at 1 ms, one with power cut. Estimate slopes from
    # forward differences, independently of the projected instantaneous balance.
    start = sol.y[:, -1]
    intervals = 1.e-6 * np.array([.1, 1., 10., 50.])
    rates = []
    for power_on in (False, True):
        branch = solve_ivp(rhs if power_on else lambda t, u: balance(u)[0],
                           (0., intervals[-1]), start, t_eval=intervals, method='BDF',
                           rtol=1.e-11, atol=1.e-14, jac_sparsity=jac)
        assert branch.success
        rates.append(-np.log((branch.y.T @ weight) / (start @ weight)) / intervals)
    off, on = rates
    return [dict(offset_over_W=delta/w, stiffness=stiffness, q_relative=q/QREF,
                 dt_us=dt*1e6, alpha_tr=result[-1]['alpha_tr'],
                 recovered_alpha=before/r_off, off_rate_s=r_off, on_rate_s=r_on,
                 heat_rate_s=result[-1]['heat_s']/result[-1]['a1'],
                 recovered_heat_rate_s=r_off-r_on)
            for dt, r_off, r_on in zip(intervals, off, on)]


def switch_test():
    out = []
    for scale, stiffness, offset in product((.5, 2.), (0., 2.), (0., .25)):
        values = slab(WIDTH, WIDTH*offset, 'A', scale*QREF, stiffness, switch=True)
        out.extend(values)
        first = values[0]
        assert abs(first['alpha_tr']-first['recovered_alpha']) < .001
        assert abs(first['recovered_heat_rate_s']/first['heat_rate_s']-1) < .001
    write('alpha_switch.csv', out)


def write(name, rows):
    with (HERE / name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def scan():
    rows, crit = [], []
    print('Reference q [m/s]', QREF)
    for w, offset, tag in product((.08, WIDTH, .16), (0., .25, .45), ('A','B')):
        delta = w*offset
        qcrit = threshold(w, delta, tag)
        meta = dict(width_mm=round(w*1000, 5), offset_over_W=offset, profile=tag)
        crit.append(dict(**meta, overlap=overlap(w, delta, tag), qcrit_m_s=qcrit,
                         qcrit_relative=qcrit/QREF))
        for stiffness, scale in product((0., 2.), (0., .5, 1., 1.5, 2.)):
            q = scale * QREF
            values = slab(w, delta, tag, q, stiffness)
            if stiffness == 0:
                t0 = values[0]
                ratio = t0['heat_s']/t0['loss_s']
                np.testing.assert_allclose(ratio, q/qcrit, rtol=1.e-4)
            rows.extend(dict(**meta, stiffness=stiffness, q_relative=scale, q_m_s=q, **v)
                        for v in values)
    write('alpha_power.csv', rows)
    write('alpha_thresholds.csv', crit)
    return rows, crit


def refinement():
    tests = []
    for w, offset, tag, scale, stiffness in (
            (WIDTH, 0., 'A', .5, 0.), (WIDTH, 0., 'A', 1., 0.),
            (WIDTH, 0., 'A', 2., 2.), (WIDTH, .25, 'A', 2., 2.),
            (.08, 0., 'B', 2., 2.), (.16, .45, 'B', 1., 0.)):
        coarse, fine = [slab(w, w*offset, tag, scale*QREF, stiffness, n=n)
                        for n in (N, 2*N)]
        for v, ref in zip(coarse, fine):
            tests.append(dict(width_mm=w*1e3, offset_over_W=offset, profile=tag,
                              q_relative=scale, stiffness=stiffness, time_ms=v['time_ms'],
                              delta_a1=abs(v['a1']-ref['a1']),
                              delta_alpha_tr=abs(v['alpha_tr']-ref['alpha_tr']),
                              delta_rate_s=abs(v['lambda_net_s']-ref['lambda_net_s'])))
    for key in ('delta_a1', 'delta_alpha_tr', 'delta_rate_s'):
        print(key, max(v[key] for v in tests))
    assert max(v['delta_a1'] for v in tests) < 1e-5
    assert max(v['delta_alpha_tr'] for v in tests) < .002
    write('alpha_refinement.csv', tests)


def plot(rows, crit):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 4.4), layout="constrained")
    for ax in (left, right):
        ax.grid(axis="y", alpha=.2)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        fmt = FuncFormatter(lambda x, _: f"{x:g}".replace(".", ","))
        ax.xaxis.set_major_formatter(fmt)
        ax.yaxis.set_major_formatter(fmt)
    left.set_title('А   Баланс при включении', loc='left', weight='bold')
    right.set_title('Б   Порог смены знака при наведении', loc='left', weight='bold')
    left.axhline(0, color='#617086', linewidth=1.1)
    left.axvline(1, ls=':', color='#617086')
    for offset, color, label in [(0., '#145979', 'По центру'), (.25, '#ad4926', 'Смещение 0,25 W'),
                                 (.45, '#167865', 'Смещение 0,45 W')]:
        chosen = [r for r in rows if r['profile']=='A' and r['width_mm']==124.7
                  and r['offset_over_W']==offset and r['stiffness']==0 and r['time_ms']==0]
        left.plot([r['q_relative'] for r in chosen],
                  [r['lambda_net_s']/r['lambda_tr_s'] for r in chosen],
                  'o-', lw=2, color=color, label=label)
    left.set_xlabel('Мощность относительно порога в центре')
    left.set_ylabel('Скорость остывания относительно исходной')
    left.set_ylim(-1.15, 1.1)
    left.legend(loc='lower left', frameon=False, fontsize=9)
    left.set_xticks([0,.5,1,1.5,2])
    for width, color in [(80., '#5d5193'), (124.7, '#145979'), (160., '#ad4926')]:
        values = [r for r in crit if r['profile']=='A' and r['width_mm']==width]
        right.plot([r['offset_over_W'] for r in values], [r['qcrit_relative'] for r in values],
                   'o-', lw=2, color=color, label=f'W = {width:g} мм'.replace('.', ','))
    right.set_xlabel('Радиальное смещение / ширина острова')
    right.set_ylabel('Порог относительно базового')
    right.set_xticks([0, .25, .45])
    right.set_ylim(0,6.25)
    right.legend(loc='upper left', frameon=False, fontsize=9)
    fig.savefig(HERE/'alpha_physics.png', dpi=155)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    samples, critical = scan()
    refinement()
    switch_test()
    if args.plot:
        plot(samples, critical)

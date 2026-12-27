"""Compare spatial resolution with knowledge of the thermal decay rate.

From the repository root: .venv/bin/python -B z_state/cooling_rate.py --plot
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebvander

from thermal_dimension import (MODES, SETTINGS, TIMES, Settings, coordinate_sets,
                               features, profiles, simulate, trajectory)

HERE = Path(__file__).resolve().parent
LOOKBACK = 200.  # microseconds before ECCD
NTRAIN, NTEST = 3000, 1000
LOG2 = np.log(2.)
SEED = 271220
GAPS = (25, 100, 200)
SIGMA = 0.001


def decay(a, tau, dt):
    return a * np.exp(-MODES**2 * dt / tau[:, None])


def dataset(kind, n, seed):
    a = profiles(n, MODES, seed)
    rng = np.random.default_rng(seed + 1)
    if kind == 'matched':
        # Identical start-of-ECCD profiles with reciprocal time factors.
        u = rng.uniform(0., LOG2, n)
        tau = 1000 * np.exp(np.r_[-u, u])
        a = np.vstack([a, a])
    elif kind == 'forward':
        tau = 1000 * np.exp(rng.uniform(-LOG2, LOG2, n))
        a = decay(a, tau, LOOKBACK)
    elif kind == 'fixed':
        tau = np.full(n, 1000.)
    else:
        raise ValueError(kind)
    return a, tau, simulate(a, MODES, SETTINGS, relaxation_us=tau)


def cross_check(a, tau, truth):
    errors = []
    for i in [np.argmin(tau), np.argmax(tau), len(tau)//3]:
        settings = Settings(relaxation=tau[i])
        off = trajectory(a[i], settings, 0, TIMES, refined=True)[0]
        on = trajectory(a[i], settings, 1, TIMES, refined=True)[0]
        errors.append(np.max(abs((off - on) * 1e9 - truth[i])))
    print("Max discrepancy from direct Radau reference [nm]:", max(errors), flush=True)
    assert max(errors) < 1e-4


def generate():
    data = {}
    for i, kind in enumerate(('matched', 'forward', 'fixed')):
        # Full paired replication is needed on test only.
        train = dataset(kind, NTRAIN // 2 if kind == 'matched' else NTRAIN, SEED + 10*i)
        test = dataset(kind, NTEST, SEED + 10*i + 2)
        cross_check(*test)
        data[kind] = train, test
        print(kind, 'ready', flush=True)
    return data


def observe(a, noise):
    """Least squares from equally spaced half-slab midpoints."""
    m = noise.shape[1]
    x = (np.arange(m) + .5) / m
    basis = np.cos(np.outer(x, MODES) * np.pi / 2)
    return (a @ basis.T + noise) @ np.linalg.pinv(basis).T


def two_frames(a, tau, gap, noise):
    # Forward data were generated at -LOOKBACK. Recover the earlier
    # snapshot analytically, then provide only observations to the estimator.
    if not 0 < gap <= LOOKBACK:
        raise ValueError("Both frames must lie within the free cooling window")
    earlier = observe(decay(a, tau, -gap), noise[:, :8])
    now = observe(a, noise[:, 8:])
    if np.any(earlier[:, 0] <= 0) or np.any(now[:, 0] <= 0):
        raise ValueError("Log-ratio needs positive fundamental amplitudes")
    rate = np.log(earlier[:, 0] / now[:, 0]) / gap
    bounded = rate.clip(1 / 2000., 1 / 500.)
    return now, 1 / bounded, np.mean(rate != bounded)


def fit(train, test, basis, log_degree=0):
    """Same cubic spatial features for both budgets, optional log-time interactions."""
    a, tau, gain = train
    b, observed_tau = test[:2]
    z = a @ basis.T
    mean, sd = z.mean(0), z.std(0)

    def design(values, time):
        spatial = features((values @ basis.T - mean) / sd)
        if not log_degree:
            return spatial
        time_basis = chebvander(np.log(time / 1000.) / LOG2, log_degree)
        return (spatial[:, :, None] * time_basis[:, None, :]).reshape(len(values), -1)

    x = design(a, tau)
    coef, _, rank, _ = np.linalg.lstsq(x, gain, rcond=None)
    assert rank == x.shape[1]
    return design(b, observed_tau) @ coef


def evaluate(data):
    shared = coordinate_sets(MODES, SETTINGS)[0]['shared'][:2]
    full = np.eye(3)
    rows = []
    errors = {}
    for i, (kind, (train, test)) in enumerate(data.items()):
        a, tau, truth = test
        assert (truth > 0).all()
        rng = np.random.default_rng(SEED + 100 + i)
        noises = [rng.standard_normal((len(part[0]), 16)) for part in (train, test)]

        def record(label, prediction, *, estimate=None, clipped=None, noise=0.):
            err = abs(truth - prediction)
            joint = err.max(1)
            errors[kind, label] = joint
            row = dict(experiment=kind, method=label, sigma_Ts=noise,
                       n=len(a), mae_nm=joint.mean(), p95_nm=np.quantile(joint, .95),
                       p95_pct=np.quantile((100 * err / truth).max(1), .95),
                       **{f'p95_{int(h)}us_nm': val
                          for h, val in zip(TIMES, np.quantile(err, .95, axis=0))},
                       tau_median_error_pct='', tau_p95_error_pct='', clipped_pct='')
            if estimate is not None:
                rel = 100 * abs(estimate / tau - 1)
                row.update(tau_median_error_pct=np.median(rel),
                           tau_p95_error_pct=np.quantile(rel, .95),
                           clipped_pct=100 * clipped)
            if kind == 'matched':
                m = len(a) // 2
                half_gap = np.max(abs(truth[:m] - truth[m:]), axis=1) / 2
                row.update(median_pair_bound_nm=np.median(half_gap),
                           p95_pair_bound_nm=np.quantile(half_gap, .95),
                           pair_bound_above_100nm_pct=100 * np.mean(half_gap > 100))
            rows.append(row)
            print(kind, label, 'P95 nm, %, tau median %, bound %:',
                  *[round(row[key], 5) if row[key] != '' else '-'
                    for key in ('p95_nm', 'p95_pct', 'tau_median_error_pct', 'clipped_pct')])

        record('two', fit(train, test, shared))
        record('three', fit(train, test, full))
        if kind == 'fixed':
            continue
        record('two_exact_tau', fit(train, test, shared, 6))
        record('three_exact_tau', fit(train, test, full, 6))
        if kind == 'matched':
            m = len(a) // 2
            np.testing.assert_array_equal(a[:m], a[m:])
            gap = np.max(abs(truth[:m] - truth[m:]), axis=1)
            print('Median and P95 half-gap [nm]:', np.quantile(gap / 2, [.5, .95]))
            print('Pairs with half-gap above 100 nm [%]:', 100 * np.mean(gap > 200))
            assert np.all(errors[kind, 'three'][:m] + errors[kind, 'three'][m:]
                          >= gap - 1e-8)
            for pct in (-20, -10, 10, 20):
                raw = tau * (1 + pct / 100)
                measured = raw.clip(500, 2000)
                record(f'two_bias_{pct:+d}', fit(train, (a, measured), shared, 6),
                       estimate=measured, clipped=np.mean(raw != measured))
            continue

        for noise in (0., SIGMA / 2, SIGMA, 2 * SIGMA):
            suffix = f'_{int(noise * 1e6)}ppm'
            samples = [(p, noise * e) for p, e in zip((train, test), noises)]
            single = [(observe(x, e), t, y) for (x, t, y), e in samples]
            record('single_three' + suffix, fit(*single, full), noise=noise)
            record('single_two' + suffix, fit(*single, shared), noise=noise)
            record('single_two_exact_tau' + suffix, fit(*single, shared, 6), noise=noise)
            for dt in GAPS:
                snapshots = [two_frames(x, t, dt, e) for (x, t, _), e in samples]
                (x, est_train, _), (b, est_test, clipped) = snapshots
                if not noise:
                    np.testing.assert_allclose(est_test, tau, rtol=1e-11)
                    np.testing.assert_allclose(b, a, atol=1e-14)
                paired = [(x, est_train, train[2]), (b, est_test)]
                # Same number of inputs and coefficients as single_three.
                cubic = [(np.column_stack([p @ shared.T, np.log(t / 1000.)]), t, y)
                         for (p, t), y in zip((paired[0][:2], paired[1]), (train[2], truth))]
                # Direct plug-in and a predictor calibrated with noisy estimates.
                for label, pred in [
                    ('plug', fit(train, paired[1], shared, 6)),
                    ('pair', fit(*paired, shared, 6)),
                    ('cubic', fit(*cubic, full)),
                ]:
                    record(f'{label}_{dt}us' + suffix, pred, estimate=est_test,
                           clipped=clipped, noise=noise)
    assert np.all(np.isfinite([r['p95_nm'] for r in rows]))
    return rows, errors


def bootstrap(errors):
    """Profile-level paired bootstrap, accounting for replicated starts."""
    rng = np.random.default_rng(SEED + 500)
    out = []
    for kind, new, old in [
        ('fixed', 'three', 'two'),
        ('matched', 'two_exact_tau', 'three'),
        ('matched', 'two_bias_+20', 'three'),
        ('matched', 'two_bias_-20', 'three'),
        *[('forward', f'pair_{dt}us_{ppm}ppm', f'single_three_{ppm}ppm')
          for ppm in (0, 500, 1000, 2000) for dt in GAPS],
        ('forward', 'cubic_200us_1000ppm', 'single_three_1000ppm'),
    ]:
        baseline, candidate = errors[kind, old], errors[kind, new]
        idx = rng.integers(0, NTEST, (1000, NTEST))
        if kind == 'matched':
            idx = np.column_stack([idx, idx + NTEST])
        delta = np.quantile(baseline[idx], .95, axis=1) - np.quantile(candidate[idx], .95, axis=1)
        lo, hi = np.quantile(delta, [.025, .975])
        out.append(dict(experiment=kind, baseline=old, candidate=new,
                        p95_reduction_nm=np.quantile(baseline, .95)-np.quantile(candidate, .95),
                        ci_low_nm=lo, ci_high_nm=hi,
                        wins_pct=100 * np.mean(candidate < baseline)))
    return out


def write(name, rows):
    with (HERE / name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    metrics = {r['method']: r for r in rows if r['experiment'] == 'forward'}
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 4.3), layout='constrained')
    for ax in (left, right):
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_ylabel('95-й процентиль ошибки, нм')
        ax.set_axisbelow(True)
        ax.grid(axis='y', alpha=.2)
    left.set_title('А   Шум 0,1% фоновой температуры', loc='left', weight='bold')
    names = ['single_three', 'pair_25us', 'pair_100us', 'pair_200us', 'single_two_exact_tau']
    labels = ['Один\nснимок', '25 мкс', '100 мкс', '200 мкс', 'Известное\nвремя']
    values = [metrics[name + '_1000ppm']['p95_nm'] for name in names]
    bars = left.bar(labels, values, color=['#a34826']+['#195c7e']*3+['#197561'], width=.72)
    left.bar_label(bars, fmt='%.1f', padding=4)
    left.set_ylim(0, 610)
    left.set_xlabel('Для двух снимков указан интервал между ними')
    right.set_title('Б   Чувствительность к шуму', loc='left', weight='bold')
    for name, label, color, style in [
        ('single_three', 'Один снимок, 16 отсчётов', '#a34826', 'o-'),
        ('pair_100us', 'Два по 8, интервал 100 мкс', '#5f5292', '^--'),
        ('pair_200us', 'Два по 8, интервал 200 мкс', '#195c7e', 's-'),
    ]:
        y = [metrics[f'{name}_{ppm}ppm']['p95_nm'] for ppm in (0, 500, 1000, 2000)]
        right.plot([0, .05, .1, .2], y, style, label=label, color=color, lw=2)
    right.set_xticks([0, .05, .1, .15, .2], ['0', '0,05', '0,10', '0,15', '0,20'])
    right.set_xlabel('Шум одного отсчёта, % фоновой температуры')
    right.set_ylim(-25, 830)
    right.legend(loc='upper left', frameon=False, fontsize=9)
    fig.savefig(HERE / 'cooling_rate.png', dpi=155)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    results, joint_errors = evaluate(generate())
    differences = bootstrap(joint_errors)
    write('cooling_metrics.csv', results)
    write('cooling_comparisons.csv', differences)
    if args.plot:
        plot(results)

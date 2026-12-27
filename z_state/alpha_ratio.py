"""ECCD switch test. alpha = thermal relaxation time AFTER / BEFORE.

Run .venv/bin/python -B z_state/alpha_ratio.py --plot from the repository root.
"""
import argparse
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from cooling_rate import (LOOKBACK, MODES, NTEST, NTRAIN, SEED, SETTINGS, SIGMA,
                          coordinate_sets, cross_check, dataset, fit,
                          observe, simulate, two_frames, write)

HERE = Path(__file__).resolve().parent
# Interpolate the *physical response* on log2(alpha), never input features.
N = 12
NODES = np.linspace(-2., 2., N + 1)
GRID = np.linspace(-2., 2., 401)
RNG_SEED = 271231


def physical_data():
    train = dataset("forward", NTRAIN, SEED + 10)
    test = dataset("forward", NTEST, SEED + 12)
    a, before, original = (np.concatenate(pair) for pair in zip(train, test))
    y = []
    for z in NODES:
        after = before * 2**z
        value = original if z == 0 else simulate(a, MODES, SETTINGS, relaxation_us=after)
        if abs(z) == 2:
            cross_check(a[NTRAIN:], after[NTRAIN:], value[NTRAIN:])
        y.append(value)
        print('alpha', 2**z, 'done', flush=True)
    return a, before, np.stack(y)


def validate(a, before, y, curve):
    # Independent off-grid ratios, one per test profile.
    rng = np.random.default_rng(RNG_SEED)
    z = rng.uniform(-2, 2, NTEST)
    actual = simulate(a[NTRAIN:], MODES, SETTINGS, relaxation_us=before[NTRAIN:] * 2**z)
    # Evaluate only the entry corresponding to each profile.
    approx = np.empty_like(actual)
    for j in range(0, NTEST, 25):
        s = slice(j, j + 25)
        ix = np.arange(25)
        approx[s] = curve(z[s])[:, NTRAIN+j:NTRAIN+j+25][ix, ix]
    error = np.max(abs(approx - actual))
    print('Max interpolation error [nm]', error)
    assert error < 1.
    np.testing.assert_allclose(curve(0.), y[N // 2], rtol=0, atol=1e-8)
    return error


def measurements(a, before):
    noise = SIGMA * np.random.default_rng(SEED + 101).standard_normal((len(a), 16))
    single = observe(a, noise)
    now, estimate, _ = two_frames(a, before, LOOKBACK, noise)
    shared = coordinate_sets(MODES, SETTINGS)[0]['shared'][:2]
    cubic = np.column_stack([now @ shared.T, np.log(estimate / 1000.)])
    return [(single, before, np.eye(3), 0), (now, estimate, shared, 6),
            (cubic, estimate, np.eye(3), 0)]


def forecasts(inputs, targets):
    # Fixed measurement design. Solve for multiple calibration regimes at once.
    outputs = targets.transpose(1, 0, 2).reshape(len(targets[0]), -1)
    forecasts = []
    for x, t, basis, degree in inputs:
        pred = fit((x[:NTRAIN], t[:NTRAIN], outputs[:NTRAIN]),
                   (x[NTRAIN:], t[NTRAIN:]), basis, degree)
        forecasts.append(pred.reshape(NTEST, len(targets), 3).transpose(1, 0, 2))
    return np.stack(forecasts, axis=1)


def metrics(alpha, regime, truth, predictions, draws=None):
    assert np.all(truth > 0)
    err = np.abs(predictions - truth[None])
    joint = err.max(axis=2)
    p = np.quantile(joint, .95, axis=1)
    pct = np.quantile((100 * err / truth).max(axis=2), .95, axis=1)
    row = dict(alpha=alpha, regime=regime, single_nm=p[0], pair_nm=p[1],
               cubic_nm=p[2], single_pct=pct[0], pair_pct=pct[1], cubic_pct=pct[2],
               gain_nm=p[0]-p[1], cubic_gain_nm=p[0]-p[2],
               pair_wins_pct=100*np.mean(joint[1] < joint[0]))
    if draws is not None:
        score = np.quantile(joint[:2, draws], .95, axis=2)
        row['ci_low_nm'], row['ci_high_nm'] = np.quantile(score[0] - score[1], [.025, .975])
    return row


def runs(rows, key):
    inside = np.array([r[key] > 0 for r in rows])
    edge = np.flatnonzero(np.diff(np.r_[0, inside, 0]))
    return [(rows[i]['alpha'], rows[j-1]['alpha']) for i, j in edge.reshape(-1, 2)]


def evaluate(a, before, y):
    inputs = measurements(a, before)
    prediction = CubicSpline(NODES, forecasts(inputs, y))
    truth = CubicSpline(NODES, y[:, NTRAIN:])
    frozen = prediction(0.)
    np.testing.assert_allclose(np.quantile(abs(frozen-truth(0.)).max(axis=2), .95, axis=1),
                               [525.95982, 161.13559, 168.29651], atol=.001, rtol=0)
    rows = []
    for z in GRID:
        rows.append(metrics(2**z, 'frozen', truth(z), frozen))
        rows.append(metrics(2**z, 'calibrated', truth(z), prediction(z)))
    for regime in ('frozen', 'calibrated'):
        group = [r for r in rows if r['regime'] == regime]
        for r in group:
            r['relative_gain_pp'] = r['single_pct'] - r['pair_pct']
        for key in ('gain_nm', 'cubic_gain_nm', 'relative_gain_pp'):
            print(regime, key, runs(group, key))
    draws = np.random.default_rng(RNG_SEED+1).integers(0, NTEST, (1000, NTEST))
    checks = []
    for alpha in (.25, .5, .67, .75, .8, .9, 1., 1.1, 1.25, 1.5, 2., 3., 4.):
        z = np.log2(alpha)
        for regime, pred in [('frozen', frozen), ('calibrated', prediction(z))]:
            r = metrics(alpha, regime, truth(z), pred, draws)
            checks.append(r)
            print(regime, alpha, *[round(r[k], 2) for k in
                  ('single_nm', 'pair_nm', 'gain_nm', 'ci_low_nm', 'ci_high_nm','single_pct','pair_pct')])
    return rows, checks, inputs, frozen


def variable_ratios(inputs, y, frozen):
    # One independent, unobserved log ratio per preparation. No test labels in fitting.
    r = np.random.default_rng(RNG_SEED + 2).uniform(-1., 1., NTRAIN + NTEST)
    curve = CubicSpline(NODES, y)
    conditional = CubicSpline(NODES, forecasts(inputs, y))
    out = []
    for factor in (1.1, 1.25, 1.5, 2., 3., 4.):
        z = r * np.log2(factor)
        labels = per_case(curve, z)
        seen = forecasts(inputs, labels[None])[0]
        oracle = np.moveaxis(per_case(conditional, z[NTRAIN:]), 0, 1)
        for name, pred in [('frozen', frozen), ('mixed_training', seen), ('known', oracle)]:
            row = metrics(factor, name, labels[NTRAIN:], pred)
            row['factor'] = row.pop('alpha')
            out.append(row)
            print('random alpha', factor, name, round(row['single_nm'], 1),
                  round(row['pair_nm'], 1), round(row['pair_wins_pct'], 1))
    return out


def per_case(curve, z):
    # One abscissa per profile. Avoid constructing the full cross-product.
    idx = np.clip(np.searchsorted(curve.x, z, side='right') - 1, 0, len(curve.x)-2)
    assert np.max(abs(z)) <= 2 and curve.c.shape[-2] == len(z)
    dx = (z-curve.x[idx]).reshape((len(z),) + (1,) * (curve.c.ndim-3))
    values = 0.
    for coef in curve.c:
        values = values * dx + coef[idx, ..., np.arange(len(z)), :]
    for i in (0, len(z)//2, len(z)-1):
        np.testing.assert_allclose(values[i], curve(z[i])[..., i, :], atol=1e-8, rtol=0)
    return values


def plot(rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6), layout='constrained')
    for ax, name, title in zip(axes, ('frozen', 'calibrated'),
                               ('А   Старая калибровка при α = 1', 'Б   Калибровка для каждого α')):
        chosen = [r for r in rows if r['regime'] == name]
        x = np.array([r['alpha'] for r in chosen])
        ax.set_xscale('log', base=2)
        ax.axvline(1, color='#64748b', ls=':', lw=1.3)
        for key, color, label, style in [('single_nm', '#ad4926', 'Один снимок', '--'),
                                         ('pair_nm', '#155e75', 'Два снимка', '-')]:
            y = np.array([r[key] for r in chosen])
            ax.plot(x, y, color=color, label=label, ls=style, lw=2.3)
            ax.scatter(x[::100], y[::100], color=color, s=18, zorder=3)
        ax.set_title(title, loc='left', weight='bold')
        ax.set_xticks([.25, .5, .75, 1, 1.5, 2, 3, 4])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{x:g}'.replace('.', ',')))
        ax.set_xlim(.24, 4.13)
        ax.set_xlabel('α = время остывания после / до ECCD')
        ax.set_ylabel('95-й процентиль ошибки, нм')
        ax.set_ylim(bottom=0)
        ax.grid(axis='y', alpha=.2)
        ax.spines[['top', 'right']].set_visible(False)
        ax.legend(loc='upper left', frameon=False)
    fig.savefig(HERE / 'alpha_ratio.png', dpi=160)
    plt.close(fig)


def check_boundaries(a, before, y, frozen):
    # Directly reintegrate on either side of observed transitions.
    checks = []
    idx = np.random.default_rng(RNG_SEED + 3).integers(0, NTEST, (1000, NTEST))
    curve = CubicSpline(NODES, y[:, NTRAIN:])
    for alpha in (.48, .49, .92, .93, 1.07, 1.08):
        actual = simulate(a[NTRAIN:], MODES, SETTINGS, relaxation_us=before[NTRAIN:] * alpha)
        row = metrics(alpha, 'direct', actual, frozen, idx)
        delta = np.max(abs(curve(np.log2(alpha)) - actual))
        assert delta < 1.
        row['max_interpolation_nm'] = delta
        relative = (100 * abs(frozen[1] - actual) / actual).max(axis=1)
        row['pair_pct_low'], row['pair_pct_high'] = np.quantile(
            np.quantile(relative[idx], .95, axis=1), [.025, .975])
        checks.append(row)
        print(row, flush=True)
    return checks


def run(a, before, y, make_plot):
    validate(a, before, y, CubicSpline(NODES, y))
    rows, checks, inputs, frozen = evaluate(a, before, y)
    random_cases = variable_ratios(inputs, y, frozen)
    boundaries = check_boundaries(a, before, y, frozen)
    write('alpha_scan.csv', rows)
    write('alpha_checks.csv', checks)
    write('alpha_variable.csv', random_cases)
    write('alpha_boundaries.csv', boundaries)
    if make_plot:
        plot(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    args = parser.parse_args()
    run(*physical_data(), args.plot)

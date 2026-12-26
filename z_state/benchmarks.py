"""Two deterministic, dimensionless/normalized examples. Time unit for ECCD: microsecond.

Run python3 benchmarks.py for the checks, add --plot to regenerate mechanisms.png.
No discharge data or Gardenia calibration is used.
"""

import argparse
from math import exp, expm1, isclose, log, sqrt
from pathlib import Path


# Fitzpatrick (2017), equations 33, 35, 73. x = xi_1, y = xi_0.
DELTA = 0.05
TARGET = 0.30


def outside(x, delta=DELTA):
    return x * (delta + (1 - delta) * exp(-x))


def slope(x, delta=DELTA):
    return delta + (1 - delta) * (1 - x) * exp(-x)


def bootstrap(x):
    y = outside(x)
    return (6.791 * (exp(-y) - exp(-x)) + 3.380 * sqrt(x) * exp(-x)
            + 0.562 * sqrt(y) * exp(-y) + 6.140 * (1 - exp(-y)))


def root(function, left, right):
    low = function(left)
    if low * function(right) > 0:
        raise ValueError('The interval must bracket a root')
    for _ in range(64):
        middle = (left + right) / 2
        if low * function(middle) <= 0:
            right = middle
        else:
            left = middle
    return (left + right) / 2


def branches():
    critical = 1 / (1 + exp(2))
    assert abs(slope(2, critical)) < 1e-14 and slope(2, 0.2) > 0
    folds = root(slope, 1, 2), root(slope, 2, 12)
    assert outside(folds[1]) < TARGET < outside(folds[0])
    edges = (0, *folds, 12)
    roots = [root(lambda x: outside(x) - TARGET, a, b)
             for a, b in zip(edges, edges[1:])]
    assert all(abs(outside(x) - TARGET) < 1e-13 for x in roots)
    drive = (bootstrap(roots[0]) + bootstrap(roots[-1])) / 2
    assert bootstrap(roots[0]) < drive < bootstrap(roots[-1])
    print(f'delta_crit={critical:.9f}, interval in xi_0={tuple(map(outside, reversed(folds)))}')
    for x in roots:
        print(f'xi_1={x:.8f}  lambda={TARGET/x:.8f}  G2={bootstrap(x):.8f}')
    print(f'D={drive:.8f}')
    return edges, roots


# Westerhof & Pratt (2014), homogeneous limit. Positive source orientation.
FAST, SLOW = 0.0884, 0.0152  # per microsecond
DURATION = 10.0


def pulse(age):
    """(j1, j2) at t=0 and pre-0 integral of J for a unit rectangular source."""
    def response(rate):
        return -expm1(-rate * DURATION) * exp(-rate * age) / rate

    j1, j2 = -response(FAST), response(SLOW)
    area = DURATION * (1 / SLOW - 1 / FAST) - j1 / FAST - j2 / SLOW
    return j1, j2, area


def current(state, t):
    return state[0] * exp(-FAST * t) + state[1] * exp(-SLOW * t)


def integrated(state, t):
    return (-state[0] * expm1(-FAST * t) / FAST
            - state[1] * expm1(-SLOW * t) / SLOW)


def check_source_balance(state, dose):
    derivative = -FAST * state[0] - SLOW * state[1]
    inferred = ((FAST - SLOW) * dose - (FAST + SLOW) * current(state, 0)
                - FAST * SLOW * state[2])
    assert isclose(derivative, inferred, abs_tol=1e-13)


def matched_pair():
    recent, single, old = map(pulse, (2, 25, 90))
    jr, js, jo = [current(state, 0) for state in (recent, single, old)]
    ar, area, ao = recent[2], single[2], old[2]
    determinant = jr * ao - jo * ar
    u = (js * ao - jo * area) / determinant
    v = (jr * area - js * ar) / determinant
    assert u > 0 and v > 0
    double = tuple(u * r + v * o for r, o in zip(recent, old))
    assert isclose(current(double, 0), js, rel_tol=1e-13)
    assert isclose(double[2], area, rel_tol=1e-13)
    check_source_balance(single, DURATION)
    check_source_balance(double, (u + v) * DURATION)
    peak = log(FAST / SLOW) / (FAST - SLOW)
    gap = (current(double, peak) - current(single, peak)) / js
    memory = (double[0] - single[0]) * (1 / FAST - 1 / SLOW) / js
    assert gap > 0 and isclose(memory, (u + v - 1) * DURATION * (1 / SLOW - 1 / FAST) / js)
    assert isclose(memory, (integrated(double, 3000) - integrated(single, 3000)) / js)
    # Cross-check each analytic prehistory integral by midpoint quadrature of
    # the causal impulse response integrated from each source time to zero.
    for age in (2, 25, 90):
        step = DURATION / 10000
        times = [age + (i + 0.5) * step for i in range(10000)]
        numerical = step * sum(integrated((-1, 1), t) for t in times)
        assert isclose(numerical, pulse(age)[2], rel_tol=2e-8)
    print(f'u={u:.10f}  v={v:.10f}  J0={js:.9f}  area={area:.9f}')
    print(f'single={single[:2]}  double={double[:2]}')
    print(f't_peak={peak:.6f} us  gap/J0={gap:.9f}  area_gap/J0={memory:.6f} us')
    return single, double, peak


def plot(edges, roots, single, double, peak):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np

    blue, orange, gray = '#175879', '#b7461a', '#617383'
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.2), layout='constrained')
    for ax in (left, right):
        ax.spines[['top', 'right']].set_visible(False)
        ax.grid(axis='y', alpha=0.18)
    for a, b, color, style in zip(edges, edges[1:], [blue, gray, orange], ['-', '--', '-']):
        xs = np.linspace(a, b, 500)
        left.plot([outside(x) for x in xs], [bootstrap(x) for x in xs],
                  color=color, ls=style, lw=2)
    left.axvline(TARGET, color=gray, lw=1, ls=':')
    for x, color in [(roots[0], blue), (roots[-1], orange)]:
        left.scatter(TARGET, bootstrap(x), color=color, zorder=3)
        left.annotate(f'{bootstrap(x):.3f}', (TARGET, bootstrap(x)),
                      xytext=(-42, 6), textcoords='offset points', color=color)
    left.set(xlim=(0.12, 0.51), ylim=(1.0, 7.4), xlabel=r'Параметр ширины $\xi_0$',
             ylabel=r'Вклад бутстреп-тока $G_2$')
    left.set_title('А   Две ветви при одной ширине', loc='left', weight='bold', pad=12)
    times = np.linspace(0, 240, 600)
    for state, color, label in [(double, orange, 'Два импульса'), (single, blue, 'Один импульс')]:
        right.plot(times, [current(state, t) / current(single, 0) for t in times],
                   color=color, lw=2.3, label=label)
    right.annotate('', xy=(peak, current(double, peak) / current(single, 0)),
                   xytext=(peak, current(single, peak) / current(single, 0)),
                   arrowprops=dict(arrowstyle='<->', color=gray))
    right.set(xlim=(0, 240), ylim=(0, 1.75), xlabel='Время после сравнения, мкс',
              ylabel=r'Ток $J(t)/J(0)$')
    right.set_title('Б   Одинаковый ток в начальный момент', loc='left', weight='bold', pad=12)
    right.legend(frameon=False)
    fig.savefig(Path(__file__).with_name('mechanisms.png'), dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--plot', action='store_true')
    options = parser.parse_args()
    transport = branches()
    eccd = matched_pair()
    if options.plot:
        plot(*transport, *eccd)

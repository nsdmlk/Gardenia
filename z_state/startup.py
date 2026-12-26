"""Sensitivity of the Gardenia Cycle 1 event times to a prescribed ECCD ramp.

Run from the repository root: python3 -B z_state/startup.py
Uses the original one-point time calibration, not the tabulated outcomes as targets.
"""

import sys
from math import exp
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import FAST, SLOW

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'ideas' / 'island_z'))
import probe  # noqa: E402
from gardenia.physics.mre import MagneticIsland  # noqa: E402

OFF = MagneticIsland(probe.PAR, 'A', on=False)
# After 32 slow decay times the residual fraction is below 2e-14.
END_US = 32 / SLOW
AREA_US = 1 / SLOW + 1 / FAST


def deficit(t):
    """Unformed fraction of the steady current after a step, time in us."""
    return (FAST * exp(-SLOW * t) - SLOW * exp(-FAST * t)) / (FAST - SLOW)


def activation_width(initial, delay):
    if delay == 0:
        return initial
    result = solve_ivp(lambda t, w: [OFF(t, w[0]) / probe.TAU], (0, delay), [initial],
                       method='DOP853', rtol=1e-12, atol=1e-14)
    if not result.success:
        raise RuntimeError(result.message)
    return result.y[0, -1]


def correction(width, channel, tolerance, end_us):
    on = probe.model(channel)

    def derivative(t, state):
        w = state[0]
        v = probe.speed(on, w)
        cd = v - probe.speed(OFF, w)
        assert v > 0 and cd > 0 and w > on.breakpoint
        shortfall = deficit(t) * cd
        return [(shortfall - v) * 1e-6, shortfall / v]

    result = solve_ivp(derivative, (0, end_us), [width, 0.0], method='DOP853',
                       rtol=tolerance, atol=[1e-14, tolerance])
    if not result.success:
        raise RuntimeError(result.message)
    final, extra_us = result.y[:, -1]
    # Independent evaluation of elapsed time plus the change in remaining time.
    check = end_us + 1e6 * probe.integrate_width(
        lambda w: 1 / probe.speed(on, w), width, final, channel)
    assert abs(check - extra_us) < 1e-5
    return extra_us


def main():
    assert deficit(0) == 1 and 0 < deficit(END_US) < 2e-14
    rows = []
    for delay in (0, 2):
        for initial in probe.WIDTHS:
            w = activation_width(initial, delay)
            for channel in probe.CHANNELS:
                on = probe.model(channel)
                frozen = AREA_US * (1 - probe.speed(OFF, w) / probe.speed(on, w))
                extra = correction(w, channel, 1e-9, END_US)
                refined = correction(w, channel, 1e-12, 40 / SLOW)
                rows.append((delay, channel, initial, w, refined, abs(extra - refined),
                             abs(frozen - refined)))
    assert len(rows) == 120
    for delay in (0, 2):
        group = [row for row in rows if row[0] == delay]
        for choice in (min, max):
            row = choice(group, key=lambda item: item[4])
            print(f'delay={delay} s {choice.__name__} {row[1]} initial={row[2]*1000:.1f} mm '
                  f'activation={row[3]*1000:.6f} mm extra={row[4]:.8f} us')
    errors = np.array([row[5:] for row in rows])
    print(f'n={len(rows)}, tau_r={probe.TAU:.9f} s, ramp area={AREA_US:.8f} us')
    print(f'max refinement change={errors[:, 0].max():.3g} us, '
          f'max frozen-width error={errors[:, 1].max():.6g} us')
    assert errors[:, 0].max() < 1e-5


if __name__ == '__main__':
    main()

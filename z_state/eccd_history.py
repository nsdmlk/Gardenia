"""Match three width observables and compare the incremental ECCD response.

Run from the repository root with python3 -B z_state/eccd_history.py.
Time is in microseconds. Width and current have arbitrary model units.
"""

from math import expm1, log

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import DURATION, FAST, SLOW, current, integrated, pulse


AGES = np.array([2, 20, 50, 110])
START = -120
HORIZON = 100
DRIFT = 0.001
COUPLING = 0.01


def constraints(age):
    """Final J, integral J and integral (-t) J for one unit pulse ending at -age."""
    j1, j2, area = pulse(age)
    first_moment = DURATION * (
        (age + DURATION / 2) * (1 / SLOW - 1 / FAST)
        - (1 / SLOW**2 - 1 / FAST**2)
    ) + j1 / FAST**2 + j2 / SLOW**2
    return current((j1, j2), 0), area, first_moment


def evolve(state, duration, source, *, fast_rate=FAST, slow_rate=SLOW,
           drift=DRIFT, coupling=COUPLING):
    """Integrate the local surrogate dW/dt = c - k J and the width integral."""
    def rhs(t, y):
        fast, slow, width, _ = y
        return [-source - fast_rate * fast, source - slow_rate * slow,
                drift - coupling * (fast + slow), width]

    result = solve_ivp(rhs, (0, duration), state, method="DOP853",
                       rtol=1e-12, atol=1e-14)
    if not result.success:
        raise RuntimeError(result.message)
    return result.y[:, -1]


def prepare(weights):
    state = np.array([0., 0., 100., 0.])
    previous = START
    for age, amplitude in reversed(list(zip(AGES, weights))):
        gap = -age - DURATION - previous
        if gap > 0:
            state = evolve(state, gap, 0)
        state = evolve(state, DURATION, amplitude)
        previous = -age
    return evolve(state, -previous, 0)


def check_current_coordinates(state, coast_width, step_width):
    """Check that (W, J, dJ/dt) predicts both futures without the width integral."""
    fast, slow, width, _ = state
    z_j = -FAST * fast - SLOW * slow
    initial = [width, fast + slow, z_j]

    def rhs(t, y, source):
        _, total, rate = y
        acceleration = (FAST - SLOW) * source - (FAST + SLOW) * rate - FAST * SLOW * total
        return [DRIFT - COUPLING * total, rate, acceleration]

    for source, expected in enumerate((coast_width, step_width)):
        result = solve_ivp(rhs, (0, HORIZON), initial, args=(source,), method="DOP853",
                           rtol=1e-12, atol=1e-14)
        if not result.success:
            raise RuntimeError(result.message)
        np.testing.assert_allclose(result.y[0, -1], expected, atol=1e-10, rtol=0)
    return z_j


def check_similarity(state, coast_width, step_width):
    """Compare dimensionless endpoints, including a broken-similarity control."""
    def response(rate_time):
        return (rate_time + expm1(-rate_time)) / rate_time**2

    # The original step has unit amplitude in model units.
    strength = COUPLING * HORIZON**2 / state[2]
    predicted = strength * (response(SLOW * HORIZON) - response(FAST * HORIZON))
    measured = (coast_width - step_width) / state[2]
    np.testing.assert_allclose(measured, predicted, atol=1e-11, rtol=0)

    length, time, current_scale = 2, 3, 5
    scaled = state * [current_scale, current_scale, length, length * time]
    coefficients = dict(fast_rate=FAST / time, slow_rate=SLOW / time,
                        drift=DRIFT * length / time,
                        coupling=COUPLING * length / (current_scale * time))
    for amplitude, reference in enumerate((coast_width, step_width)):
        source = amplitude * current_scale / time
        result = evolve(scaled, HORIZON * time, source, **coefficients)
        np.testing.assert_allclose(result[2] / scaled[2], reference / state[2],
                                   atol=1e-11, rtol=0)

    # Change only the slow rate relative to the scaled experiment.
    coefficients["slow_rate"] *= 2
    off = evolve(scaled, HORIZON * time, 0, **coefficients)
    on = evolve(scaled, HORIZON * time, current_scale / time, **coefficients)
    changed = (off[2] - on[2]) / scaled[2]
    predicted_control = strength * (response(2 * SLOW * HORIZON) - response(FAST * HORIZON))
    np.testing.assert_allclose(changed, predicted_control, atol=1e-11, rtol=0)
    assert 0 < changed < measured
    return measured, changed


def main():
    matrix = np.array([constraints(age) for age in AGES]).T
    # Fix the most recent pulse at unity and match all three constraints.
    weights = np.r_[1., np.linalg.solve(matrix[:, 1:], -matrix[:, 0])]
    a, b = np.maximum(weights, 0), np.maximum(-weights, 0)
    np.testing.assert_allclose(matrix @ a, matrix @ b, rtol=1e-11)
    left, right = prepare(a), prepare(b)
    j0 = current(left, 0)
    np.testing.assert_allclose([j0, *left[2:]], [current(right, 0), *right[2:]],
                               rtol=1e-11)
    peak = log(FAST / SLOW) / (FAST - SLOW)
    relative_peak = current(left - right, peak) / j0
    coast = np.array([evolve(y, HORIZON, 0)[2] for y in (left, right)])
    step = np.array([evolve(y, HORIZON, 1)[2] for y in (left, right)])
    rates = [check_current_coordinates(y, off, on)
             for y, off, on in zip((left, right), coast, step)]
    print(f"Initial Z_J = dJ/dt: A={rates[0]:.9f}, B={rates[1]:.9f}")
    for label, state, off, on in zip("AB", (left, right), coast, step):
        matched, changed = check_similarity(state, off, on)
        print(f"{label}: G_H/W0 = {matched:.9f}, doubled slow rate = {changed:.9f}")
    gain = coast - step
    np.testing.assert_allclose(gain[0], gain[1], atol=1e-10, rtol=0)
    area_gap = integrated(left - right, HORIZON) / j0
    np.testing.assert_allclose(coast[1] - coast[0], COUPLING * j0 * area_gap, rtol=1e-10)
    assert area_gap > 0 and gain[0] > 0
    print("Pulse amplitudes A and B in order of ages", AGES, "us")
    print(a, b)
    print("J0, integral J, integral (-t) J:", matrix @ a)
    print(f"Peak current gap / J0 = {relative_peak:.8f} at {peak:.5f} us")
    print(f"Integrated current gap / J0 at {HORIZON} us = {area_gap:.6f} us")
    print("Width with source off:", coast, "with step:", step)
    print("Incremental suppression A and B:", gain)


if __name__ == "__main__":
    main()

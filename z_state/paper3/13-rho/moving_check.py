"""Independent method-of-lines check of one adverse trajectory. Units: mm and ms."""

from math import cos, exp, pi, sin, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags

X, T, LENGTH = 1.298, 48.0, 0.01
K = pi / 2
F0 = 1 - exp(-1)
RS = 1.9 / sqrt(6)
TIME_FACTOR = RS**2 / 1021.7582426484306
B_THETA = RS * 5.51 / (1.5 * 6.2)
PREFACTOR = TIME_FACTOR * 64e-7 * pi**1.5 * 110200 / B_THETA
BEAM = 30.0
FAST, SLOW = 88.4, 15.2


def free_speed(width):
    w = width / 1000
    drive = (
        w / (w * w + (RS / 100) ** 2)
        + w / (w * w + 28 * (RS / 50) ** 2)
        - (0.015 * RS) ** 2 / w**3
    )
    return TIME_FACTOR * (-3 / RS - w / (2.44 * 1.9**2) + sqrt(RS / 6.2) * drive / 2)


def shape(grid, rho, eta):
    if rho == 0:
        return np.cos(K * grid)
    a = brentq(lambda s: cos(K * s) + K * s * sin(K * s) - 1 - rho, 0, 0.375)
    b = brentq(lambda s: cos(K * s) + K * (s - 1) * sin(K * s) - rho, 0.5, 1)
    # Convex change of variable removes the cusp at the reflecting centre.
    u = (np.hypot(grid, eta) - eta) / (np.hypot(1, eta) - eta)
    return np.where(
        u < a,
        1 - K * sin(K * a) * u,
        np.where(u > b, K * sin(K * b) * (1 - u), np.cos(K * u) - rho),
    )


def simulate(n, rho, eta=0.0, rtol=2.0e-9):
    grid = np.linspace(0, 1, n + 1)
    initial = shape(grid, rho, eta)
    assert np.max(abs(initial - np.cos(K * grid))) <= rho + 1.0e-12
    assert np.diff(initial).max() <= 1.0e-14 and np.diff(initial, 2).max() < 1.0e-13
    width = brentq(free_speed, 16.5, 16.52) + 0.003
    state = np.r_[0.009 * initial[:-1], width, 0.0, 0.0, 0.0]
    # Constant stiff part as quasi-Newton Jacobian. The full nonlinear
    # residual below includes the moving grid and current feedback.
    main = np.r_[np.full(n, -2.0), np.zeros(4)]
    lower = np.r_[np.ones(n - 1), np.zeros(4)]
    upper = lower.copy()
    upper[0] = 2
    jac = diags((lower, main, upper), (-1, 0, 1), format="csc") * (
        400 * n * n / width**2
    )
    jac += diags(np.r_[np.zeros(n + 1), -FAST, -SLOW, 0], format="csc")

    def advance(duration, offset, power):
        def rhs(_, y):
            w, fast, slow, _ = y[-4:]
            current = (FAST * slow - SLOW * fast) / (FAST - SLOW)
            coupled = 1000 * PREFACTOR * (0.102 / w + 0.07 / BEAM - 0.021 * w / BEAM**2)
            dw = free_speed(w) - coupled * exp(-((offset / BEAM) ** 2)) * current
            theta = np.empty(n + 2)
            theta[1:-1], theta[0], theta[-1] = y[:-4], y[1], 0.0
            derivative = np.empty_like(y)
            derivative[:-4] = (
                400 * n * n / w**2 * (theta[2:] + theta[:-2] - 2 * theta[1:-1])
            )
            derivative[:-4] += (dw / w) * grid[:-1] * n / 2 * (theta[2:] - theta[:-2])
            absorbed = 0.0
            if power:
                s = grid * w / 2
                beam = (
                    np.exp(-(((s - offset) / BEAM) ** 2))
                    + np.exp(-(((s + offset) / BEAM) ** 2))
                ) / 2
                response = beam * (1 - np.exp(-np.exp(8 * theta[1:])))
                derivative[:-4] += (
                    power * 4.365363490834583 / (BEAM * sqrt(pi)) * response[:-1]
                )
                absorbed = (
                    w
                    / (BEAM * sqrt(pi))
                    * (response[1:-1].sum() + (response[0] + response[-1]) / 2)
                    / n
                )
            source = power * absorbed / F0
            derivative[-4:] = (
                dw,
                FAST * (source - fast),
                SLOW * (source - slow),
                100 * absorbed / LENGTH,
            )
            return derivative

        sol = solve_ivp(
            rhs,
            (0, duration),
            state,
            method="BDF",
            jac=jac,
            rtol=rtol,
            atol=rtol * 1e-5,
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y[:, -1].copy()

    signals = []
    for t, next_t, p in [(0, X, 0.09025), (X, T, 0.09975), (T, None, 0.09025)]:
        offset = 5 - 0.025 * t
        state[-1] = 0
        state = advance(LENGTH, offset, p)
        signals.append(0.95 * state[-1])
        if next_t is not None:
            state = advance(next_t - t - LENGTH, offset, 0.0)
    return (1 - X / T) * signals[0] - signals[1] + X / T * signals[2]


def main():
    print("cells eta root_for_witness D_at_0.03562 D_at_0.036")
    for n, eta in [(128, 0.0), (256, 0.0), (512, 0.0), (1024, 0.0), (1024, 1.0e-5)]:

        def residual(rho):
            return simulate(n, rho, eta) - 0.43021

        left, right = residual(0.03562), residual(0.036)
        assert left > 0 > right
        root = brentq(residual, 0.03562, 0.036, xtol=2.0e-9)
        print(
            n,
            eta,
            f"{root:.9f}",
            f"{left+.43021:.10f}",
            f"{right+.43021:.10f}",
            flush=True,
        )
    print("rho, noiseless D, D with worst hot noise; n=1024, eta=1e-5")
    for rho in (
        0,
        0.01,
        0.03,
        0.035,
        0.0355,
        0.03562,
        0.0357,
        0.0358,
        0.0359,
        0.036,
        0.0361,
        0.0362,
        0.04,
        0.05,
    ):
        value = simulate(1024, rho, 1.0e-5)
        print(f"{rho:.6f} {value:.10f} {value-.2:.10f}")
    tight = simulate(1024, 0.036, 1.0e-5, rtol=2.0e-10)
    assert abs(tight - simulate(1024, 0.036, 1.0e-5)) < 1.0e-7
    print(f"tighter time tolerance at rho=.036: {tight:.10f}")
    print("PASS")


if __name__ == "__main__":
    main()

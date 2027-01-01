"""Search the spectral upper estimate. The continuum check is verify_bounds.py."""

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import differential_evolution
from check_motion import scan


def search():
    n = np.arange(1, 32, 2)
    k = n * np.pi / 2
    a = np.linspace(0, 1, 401)
    m = np.sinc(np.outer(1 - a, k / np.pi)) * np.sin(k) / k
    u, w = leggauss(96)
    s = (u + 1) * (scan.U + 0.003) / 4
    g = (np.exp(-(((s - 5) / 30) ** 2)) + np.exp(-(((s + 5) / 30) ** 2))) / 2
    b = np.cos(np.outer(k, (u + 1) / 2)) @ (g * w)
    # Grid search only supplies coefficients, not an upper certificate.
    v = np.outer(np.linspace(0.122, 0.14, 9), n**2 / scan.TAU - 0.43)
    B = -b * np.expm1(-v) / v
    x = np.linspace(0, 1, 401)

    def objective(hj):
        h, j = hj
        if 3 * h + 5 * j >= 1:
            return 1.0
        z = m[:, 0] - h * m[:, 1] + j * m[:, 2]
        spread = np.ptp(m - np.outer(z / z[-1], m[-1]), axis=0)
        e = (
            abs(np.outer(h * B[:, 0], x) + np.outer(B[:, 1], x**9)) * spread[1]
            + abs(np.outer(B[:, 2], x**25) - np.outer(j * B[:, 0], x)) * spread[2]
            + np.outer(abs(B[:, 3:]) @ spread[3:], x**49)
        )
        return e.max()

    result = differential_evolution(
        objective, [(0, 0.12), (0, 0.04)], seed=21, tol=1e-9
    )
    print("diagnostic minimiser", result.x, "proxy", result.fun)
    print("three-mode candidate", objective((0.061, 0.014)))
    print("first mode", objective((0.0, 0.0)))
    return result.x


if __name__ == "__main__":
    search()

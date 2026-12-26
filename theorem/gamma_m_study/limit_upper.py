"""R -> infinity limit of the FINITE_BOUND recursion: explicit upper bound for gamma_m.

Gamma_m = least tau >= 3/2 with beta_s + tau >= 2 for 0 <= s <= m-3, where
beta_0 = tau, beta_{s+1} = min(tau, max(tau - (3-beta_s)/tau, tau^2-1-tau(2-beta_s))).
Also cross-checks against U_m(R)/R from theorem/finite_bound.py for large R.
"""
import sys
from pathlib import Path
from fractions import Fraction as Q
sys.path.insert(0, __import__("os").environ.get("GARDENIA_REPO", Path(__file__).resolve().parents[2]))
from theorem.finite_bound import enclose


def ok(tau, m):
    if m < 4:
        raise ValueError("The finite-size envelope requires m >= 4")
    if 2 * tau * tau - 3 * tau - 1 >= 0:      # tau >= (3+sqrt17)/4: always certified
        return True
    beta = tau
    for _ in range(m - 3):
        beta = min(tau, max(tau - (3 - beta) / tau, tau * tau - 1 - tau * (2 - beta)))
        if beta + tau < 2:
            return False
    return True


def Gamma(m, bits=50):
    lo, hi = Q(3, 2), Q(2)
    if ok(lo, m):
        return lo, lo
    for _ in range(bits):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if ok(mid, m) else (mid, hi)
    return lo, hi


if __name__ == "__main__":
    for m in (4, 5, 6, 7, 8, 10, 16, 32, 64):
        g = float(Gamma(m)[1])
        u = float(enclose(10**6, m, bits=40)[1]) / 10**6
        print(f"m={m:3d}  Gamma_m={g:.9f}   U_m(1e6)/1e6={u:.9f}")
    print("limit (3+sqrt17)/4 =", (3 + 17 ** .5) / 4)


def closed_form(m):
    """Polynomial whose largest real root is Gamma_m (see GAMMA_M_GENERAL.md, sec. 4)."""
    if m < 4:
        raise ValueError("The finite-size envelope requires m >= 4")
    import sympy as sp
    x = sp.Symbol("x")
    c = 2 * x**2 - 3 * x - 1
    if m % 2 == 0:
        p = x**((m - 4) // 2) * c - 2 * (x - 2)
    else:
        p = x**((m - 3) // 2) * c - (x - 2) * (x + 1)
    return sp.Poly(sp.expand(p), x)


def check_closed_form(mmax=40, eps=Q(1, 10**12)):
    """Exact check: recursion fails just below the root and passes just above."""
    for m in range(4, mmax + 1):
        p = closed_form(m)
        lo, hi = max(p.intervals(eps=eps), key=lambda iv: iv[0][1])[0]
        lo, hi = Q(int(lo.p), int(lo.q)), Q(int(hi.p), int(hi.q))
        if lo == hi:            # rational root (m = 4: 3/2)
            assert ok(lo, m) and not ok(lo - eps, m), m
        else:
            assert not ok(lo - eps, m) and ok(hi + eps, m), m
    return True


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "check":
    print("closed form verified exactly for m = 4..40:", check_closed_form())

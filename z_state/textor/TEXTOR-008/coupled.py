"""A stricter hypothesis: same D and beam strength, local equilibrium before switch-off."""

import numpy as np
from data008 import FILES, Trace, BEAM, T_ON, T_OFF, write
from model import basis, phi, advance, observe
from fit import GRID, ranges, TOLS


def steady(ds, q, w, n=12):
    x, k, mat, project, _ = basis(n)
    load = np.exp(-((0.5 * w * x / BEAM) ** 2)) / (np.sqrt(np.pi) * BEAM)
    factor = q[:, None] / ds[:, None] * (w / (2 * k)) ** 2
    modes = np.zeros((len(ds), n))
    for _ in range(60):
        new = factor * ((phi(modes @ mat) * load) @ project)
        if np.max(abs(new - modes)) < 1e-12:
            return new
        modes = new
    raise ArithmeticError("Steady iteration failed")


def predicted(tr, ds, q, n=12, dt=0.05):
    init = steady(ds, q, tr("woff", 0.0), n)
    on = advance(tr, "on", ds, q, n=n, dt=dt, end=20.0)
    off = advance(tr, "off", ds, n=n, dt=dt, initial=init, end=10.0)
    return np.hstack((observe(on, T_ON), observe(off, T_OFF))) + tr.bg["pre"]


def coupled(tr, ds, n=12, dt=0.05, steps=17):
    obs = np.r_[tr("on", T_ON), tr("off", T_OFF)]
    lo = np.zeros_like(ds)
    hi = 32 * ds + 3

    def residual(q):
        r = predicted(tr, ds, q, n, dt) - obs
        return r, r.max(axis=1) + r.min(axis=1)

    assert np.all(residual(hi)[1] > 0)
    for _ in range(steps):
        q = (lo + hi) / 2
        above = residual(q)[1] > 0
        hi = np.where(above, q, hi)
        lo = np.where(above, lo, q)
    q = (lo + hi) / 2
    r, gap = residual(q)
    assert np.max(abs(gap)) < 0.00015
    a, b = np.split(r, [len(T_ON)], axis=1)
    return (
        q,
        100 * np.max(abs(a), axis=1),
        100 * np.max(abs(b), axis=1),
        100 * (b[:, 0] + obs[len(T_ON)]),
    )


if __name__ == "__main__":
    profiles = []
    summary = []
    for src in FILES:
        tr = Trace(src)
        q, a, b, p = coupled(tr, GRID)
        worst = np.maximum(a, b)
        i = worst.argmin()
        print(src, GRID[i], q[i], a[i], b[i], p[i], flush=True)
        profiles.extend(
            dict(source=src, D=d, q=v, e_on_pp=h, e_off_pp=c, peak_pct=z)
            for d, v, h, c, z in zip(GRID, q, a, b, p)
        )
        for tol in TOLS:
            summary.append(
                dict(
                    source=src,
                    D_common=GRID[i],
                    q=q[i],
                    e_common_pp=worst[i],
                    peak_pred_pct=p[i],
                    peak_line_pct=100 * tr.top["at0"],
                    error_pp=tol,
                    common=ranges(GRID, worst <= tol),
                )
            )
    write("coupled.csv", profiles)
    write("coupled_ranges.csv", summary)

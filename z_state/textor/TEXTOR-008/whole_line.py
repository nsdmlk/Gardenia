"""Sensitivity to the frame grid. Dense comparisons to the drawing, not more samples."""

import numpy as np
from data008 import FILES, Trace, write
from coupled import steady
from model import advance, observe
from fit import GRID


def worst(tr, ds, q, edge, stamps, background="pre", n=12, dt=0.05):
    init = steady(ds, q, tr("woff", 0), n) if edge == "off" else None
    end = 20.0 if edge == "on" else 10.0
    sol = advance(tr, edge, ds, q, initial=init, n=n, dt=dt, end=end)
    obs = tr(edge, stamps)
    y = observe(sol, stamps)
    if background == "pre":
        fitted = tr.bg["pre"] + y
    elif background == "quadrature":
        fitted = np.hypot(tr.bg["pre"], y)
    else:
        raise ValueError(background)
    e = fitted - obs
    return e.min(axis=1), e.max(axis=1)


def dense(ds, sources, grid=0.05, background="pre", n=12, dt=0.05, steps=17):
    series = []
    for s in sources:
        tr = Trace(s)
        for edge, end in [("on", 20.0), ("off", 10.0)]:
            stamps = np.unique(
                np.r_[
                    tr.segment(edge, 0.0, end)[0],
                    np.linspace(0.0, end, round(end / grid) + 1),
                ]
            )
            series.append((tr, edge, stamps))

    def bounds(q):
        hi, lo = [], []
        for tr, edge, stamps in series:
            a, b = worst(tr, ds, q, edge, stamps, background, n, dt)
            lo.append(a)
            hi.append(b)
        return np.min(lo, axis=0), np.max(hi, axis=0)

    lo, hi = np.zeros_like(ds), 32 * ds + 3
    assert np.all(sum(bounds(lo)) < 0) and np.all(sum(bounds(hi)) > 0)
    for _ in range(steps):
        mid = (lo + hi) / 2
        upper = sum(bounds(mid)) > 0
        hi = np.where(upper, mid, hi)
        lo = np.where(upper, lo, mid)
    q = (lo + hi) / 2
    a, b = bounds(q)
    assert np.max(abs(a + b)) < 0.00015
    return q, 100 * np.maximum(-a, b)


if __name__ == "__main__":
    report = []
    for bg in ["pre", "quadrature"]:
        for sources in [["EPS"], ["thesis"], list(FILES)]:
            q, loss = dense(GRID, sources, background=bg)
            i = loss.argmin()
            ref = np.round(GRID[i] + np.arange(-10, 11) * 0.001, 6)
            qr, er = dense(ref, sources, 0.01, bg, 24, 0.025, 20)
            for n, ds, amps, errors in [(12, GRID, q, loss), (24, ref, qr, er)]:
                k = errors.argmin()
                entry = dict(
                    sources="+".join(sources),
                    background=bg,
                    n=n,
                    D=ds[k],
                    q=amps[k],
                    max_pp=errors[k],
                    D_left=ds[0],
                    D_right=ds[-1],
                )
                print(entry, flush=True)
                report.append(entry)
    write("whole_line.csv", report)

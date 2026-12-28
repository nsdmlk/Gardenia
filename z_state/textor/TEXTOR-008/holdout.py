"""Check transfer across the switch and between the fitted 2 ms sample times."""

import numpy as np
from data008 import FILES, Trace, write, rows
from coupled import steady
from model import advance, observe


def crossing(t, z, p):
    i = np.flatnonzero(z >= p)[0]
    assert i > 0
    return t[i - 1] + (t[i] - t[i - 1]) * (p - z[i - 1]) / (z[i] - z[i - 1])


def duration(t, v, edge, bg, tr):
    z = (v - bg) / (v.max() - bg) if edge == "on" else 1 - (v - bg) / (v[0] - bg)
    left, right = [crossing(t, z, p) for p in (0.1, 0.9)]
    return right - left, np.log(9) / tr.clock("w" + edge, left, right)


def audit():
    shared = min(
        (r for r in rows("shared.csv") if int(r["n"]) == 24),
        key=lambda r: float(r["max_pp"]),
    )
    for src in FILES:
        tr = Trace(src)
        fit = next(
            r
            for r in rows("refinement.csv")
            if r["source"] == src and r["case"] == "main" and int(r["n"]) == 24
        )
        for name, case in [("heating_only", fit), ("shared", shared)]:
            d, q = np.array([float(case["D"])]), np.array([float(case["q"])])
            for edge, end in [("on", 20.0), ("off", 10.0)]:
                init = steady(d, q, tr("woff", 0), 36) if edge == "off" else None
                sol = advance(tr, edge, d, q, initial=init, n=36, dt=0.0125, end=end)
                t = np.arange(int(end * 200) + 1) / 200
                y = tr(edge, t)
                z = observe(sol, t)[0] + tr.bg["pre"]
                observed, do = duration(t, y, edge, tr.bg["pre"], tr)
                predicted, dp = duration(t, z, edge, tr.bg["pre"], tr)
                gap = 100 * abs(y - z)
                yield dict(
                    source=src,
                    case=name,
                    edge=edge,
                    D=d[0],
                    q=q[0],
                    sampled_pp=gap[::400].max(),
                    half_step_pp=gap[200::400].max(),
                    dense_pp=gap.max(),
                    where_ms=t[gap.argmax()],
                    line_10_90_ms=observed,
                    model_10_90_ms=predicted,
                    line_proxy=do,
                    model_proxy=dp,
                )


if __name__ == "__main__":
    write("holdout.csv", audit())

"""Stress test for the two alternative graphical representations, with one pair (D,q)."""

import numpy as np
from data008 import FILES, Trace, T_ON, T_OFF, write
from coupled import predicted
from model import advance, observe
from fit import GRID


def shared(ds, n, dt, steps, heat_only=False):
    traces = [Trace(s) for s in FILES]
    values = [np.r_[tr("on", T_ON), tr("off", T_OFF)] for tr in traces]

    def loss(q):
        if heat_only:
            return np.concatenate(
                [
                    observe(advance(tr, "on", ds, q, n=n, dt=dt, end=20.0), T_ON)
                    + tr.bg["pre"]
                    - v[: len(T_ON)]
                    for tr, v in zip(traces, values)
                ],
                axis=1,
            )
        return np.concatenate(
            [predicted(tr, ds, q, n, dt) - v for tr, v in zip(traces, values)], axis=1
        )

    lo = np.zeros_like(ds)
    hi = 32 * ds + 3
    for endpoint, sgn in [(lo, -1), (hi, 1)]:
        r = loss(endpoint)
        assert np.all((r.max(axis=1) + r.min(axis=1)) * sgn > 0)
    for _ in range(steps):
        q = (lo + hi) / 2
        r = loss(q)
        above = r.max(axis=1) + r.min(axis=1) > 0
        hi = np.where(above, q, hi)
        lo = np.where(above, lo, q)
    q = (lo + hi) / 2
    r = loss(q)
    assert np.max(abs(r.min(axis=1) + r.max(axis=1))) < 0.0001
    return q, r.reshape(len(ds), 2, -1) * 100


if __name__ == "__main__":
    results = []
    witnesses = []
    for ds, n, dt, steps in [
        (GRID, 12, 0.05, 17),
        (np.arange(260, 411) * 0.001, 24, 0.025, 20),
    ]:
        q, r = shared(ds, n, dt, steps)
        loss = np.max(abs(r), axis=(1, 2))
        i = loss.argmin()
        print(n, ds[i], q[i], loss[i], flush=True)
        hq, hr = shared(ds, n, dt, steps, heat_only=True)
        heating = np.max(abs(hr), axis=(1, 2))
        assert np.min(heating) <= loss[i] + 0.001
        for d, amp, part, peak, heat, hot_q in zip(ds, q, r, loss, heating, hq):
            a = np.max(abs(part[:, : len(T_ON)]), axis=1)
            b = np.max(abs(part[:, len(T_ON) :]), axis=1)
            results.append(
                dict(
                    n=n,
                    D=d,
                    q=amp,
                    EPS_on_pp=a[0],
                    EPS_off_pp=b[0],
                    thesis_on_pp=a[1],
                    thesis_off_pp=b[1],
                    max_pp=peak,
                    heat_lower_pp=heat,
                    heat_q=hot_q,
                )
            )
        for src, res in zip(FILES, r[i]):
            tr = Trace(src)
            for edge, ts, v in zip(
                ["on", "off"], [T_ON, T_OFF], np.split(res, [len(T_ON)])
            ):
                for t, obs, err in zip(ts, tr(edge, ts), v):
                    witnesses.append(
                        dict(
                            n=n,
                            D=ds[i],
                            q=q[i],
                            source=src,
                            edge=edge,
                            t_ms=t,
                            obs_pct=100 * obs,
                            pred_pct=100 * obs + err,
                            error_pp=err,
                        )
                    )
    write("shared.csv", results)
    write("witness.csv", witnesses)

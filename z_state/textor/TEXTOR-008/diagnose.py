"""Resolution, alternative scaling and heating-only prediction of the switch-off curve."""

import numpy as np
from data008 import FILES, T_OFF, T_ON, Trace, write
from fit import errors
from coupled import predicted, coupled


def refined():
    # Zoom around the full-grid minima. Only the base case uses amplitude normalisation.
    result, holdout, scale = [], [], []
    for src in FILES:
        tr = Trace(src)
        a = tr.bg["pre"]
        amp = (tr.segment("on", 0, 20)[1].max() - a, tr.top["at0"] - a)
        ds = np.arange(250, 461) * 0.001
        for n, dt in [(12, 0.05), (24, 0.025)]:
            e, f, q = errors(tr, ds, n=n, dt=dt, steps=20)
            i, j, k = np.argmin(e), np.argmin(f), np.argmin(np.maximum(e, f))
            rel_on, rel_off = e / amp[0], f / amp[1]
            m = np.maximum(rel_on, rel_off).argmin()
            scale.append(
                dict(
                    source=src,
                    n=n,
                    on_amplitude_pp=100 * amp[0],
                    off_amplitude_pp=100 * amp[1],
                    D_relative=ds[m],
                    e_separate_pct=max(rel_on[i], rel_off[j]),
                    e_common_pct=max(rel_on[m], rel_off[m]),
                    on_pct=rel_on[m],
                    off_pct=rel_off[m],
                )
            )
            result.append(
                dict(
                    source=src,
                    n=n,
                    max_step_ms=dt,
                    case="main",
                    D=ds[k],
                    q=q[k],
                    D_on=ds[i],
                    D_off=ds[j],
                    on_pp=e[k],
                    off_pp=f[k],
                    e_separate_pp=max(e[i], f[j]),
                    e_common_pp=max(e[k], f[k]),
                )
            )
            # Fit D and q with the heating data alone. No use of observed cooling amplitude.
            pred = predicted(tr, ds[i : i + 1], q[i : i + 1], n, dt)[0, len(T_ON) :]
            for t, v, obs in zip(T_OFF, pred, tr("off", T_OFF)):
                holdout.append(
                    dict(
                        source=src,
                        n=n,
                        D=ds[i],
                        q=q[i],
                        t_ms=t,
                        pred_pct=100 * v,
                        obs_pct=100 * obs,
                        error_pp=100 * (v - obs),
                    )
                )
            qc, ec, fc, _ = coupled(tr, ds, n, dt, steps=20)
            m = np.maximum(ec, fc).argmin()
            result.append(
                dict(
                    source=src,
                    n=n,
                    max_step_ms=dt,
                    case="coupled",
                    D=ds[m],
                    q=qc[m],
                    D_on="",
                    D_off="",
                    on_pp=ec[m],
                    off_pp=fc[m],
                    e_separate_pp="",
                    e_common_pp=max(ec[m], fc[m]),
                )
            )
            print(
                src,
                n,
                ds[k],
                ds[m],
                np.max(abs(pred - tr("off", T_OFF))) * 100,
                flush=True,
            )
    write("refinement.csv", result)
    write("relative.csv", scale)
    write("transfer.csv", holdout)


if __name__ == "__main__":
    refined()

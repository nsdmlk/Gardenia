"""009C/D. Simultaneously fit nested models with independent bounded damped steps."""

import numpy as np
from common import save, FILES
from evolution import OBS, TIMES, LOW, HIGH, KINDS, forward, metrics


def masks():
    full = np.ones_like(OBS, dtype=bool)
    odd = np.tile((TIMES % 4) == 2, (2, 1))
    return dict(
        all=full,
        even=~odd,
        odd=odd,
        EPS=full & np.array([[True], [False]]),
        thesis=full & np.array([[False], [True]]),
    )


def jobs():
    for train, mask in masks().items():
        for timing in ["fixed", "fit"]:
            for kind in KINDS:
                for seed in (
                    [0, 1, 2, 3]
                    if "memory" in kind or kind == "width_switch"
                    else [0, 1]
                ):
                    d, q, b, tau, shift = [
                        (0.3, 2.8, 0.0, 2.0, 0.0),
                        (0.45, 3.9, 0.5, 8.0, -0.7),
                        (0.23, 2.2, -0.5, 1.0, 0.5),
                        (0.3, 2.8, -0.7, 15.0, -0.4),
                    ][seed]
                    a = b if "width" in kind else 0.0
                    if kind in ["constant", "width"]:
                        b = 0.0
                    if "memory" not in kind:
                        tau = 0.0
                    if timing == "fixed":
                        shift = 0.0
                    active = [
                        True,
                        True,
                        kind not in ["constant", "width"],
                        "memory" in kind,
                        timing == "fit",
                        "width" in kind,
                    ]
                    yield (
                        (train, timing, kind, seed),
                        mask,
                        [d, q, b, tau, shift, a],
                        active,
                    )


def fit(init, masks, active, steps, n, dt):
    p = init.copy()
    scale = np.array([0.25, 2.0, 0.7, 5.0, 0.8, 0.7])
    vary = scale * active
    lam = np.ones(len(p)) * 0.05

    def residual(par):
        return (forward(par, n, dt) - OBS).reshape(len(par), -1)

    mask = masks.reshape(len(p), -1)
    r = residual(p) * mask
    for step in range(steps):
        # One-sided derivative at the upper bound, including the timing endpoint.
        h = 1.0e-4
        i, j = np.where(active)
        vals = p[i].copy()
        sign = np.where(vals[np.arange(len(i)), j] + scale[j] * h > HIGH[j], -1.0, 1.0)
        vals[np.arange(len(i)), j] += scale[j] * h * sign
        jac = np.zeros((len(p), p.shape[1], r.shape[1]))
        jac[i, j] = (residual(vals) * mask[i] - r[i]) / (sign[:, None] * h)
        g = (jac @ r[:, :, None])[:, :, 0]
        H = jac @ jac.swapaxes(1, 2)
        block = (
            ((p <= LOW + 1e-9) & (g > 0)) | ((p >= HIGH - 1e-9) & (g < 0)) | (~active)
        )
        H[block, :] = 0
        g[block] = 0
        damp = lam[:, None] * (1 + np.diagonal(H, axis1=1, axis2=2))
        u = np.linalg.solve(H + np.eye(p.shape[1]) * damp[:, :, None], -g[:, :, None])[
            :, :, 0
        ]
        test = np.where(active, np.clip(p + vary * u, LOW, HIGH), p)
        rr = residual(test) * mask
        ok = (rr**2).sum(1) < (r**2).sum(1)
        lam = np.clip(lam * np.where(ok, 0.35, 5.0), 1e-8, 1e8)
        p[ok] = test[ok]
        r[ok] = rr[ok]
        if step % 5 == 0:
            print("step", step, float((r**2).sum()), flush=True)
    return p, np.sum(r * r, axis=1)


def export(labels, mask, p):
    y = forward(p, 24, 0.025)
    dif = y - OBS
    end = forward(p, 12, 0.05)

    def rmse(v):
        return np.sqrt(np.mean(v * v))

    fits = []
    lines = []
    checks = []
    for i, label in enumerate(labels):
        train, timing, kind, seed = label
        ref = dict(train=train, timing=timing, kind=kind)
        d, q, b, tau, shift, a = p[i]
        r = dif[i]
        fits.append(
            dict(
                **ref,
                seed=seed,
                D=d,
                q=q,
                a=a,
                b=b,
                tau_ms=tau if "memory" in kind else "",
                shift_ms=shift,
                train_rmse=rmse(r[mask[i]]),
                test_rmse=rmse(r[~mask[i]]) if train != "all" else "",
                rmse=rmse(r),
                max_pp=abs(r).max(),
                on_rmse=rmse(r[:, :11]),
                off_rmse=rmse(r[:, 11:]),
                refine_pp=np.max(abs(y[i] - end[i])),
            )
        )
        if train == "all":
            for k, src in enumerate(FILES):
                for j, t in enumerate(TIMES):
                    lines.append(
                        dict(
                            **ref,
                            source=src,
                            edge="on" if j < 11 else "off",
                            t_ms=t,
                            signal_pp=OBS[k, j],
                            fit_pp=y[i, k, j],
                            error_pp=r[k, j],
                        )
                    )
    use = [i for i, label in enumerate(labels) if label[0] == "all"]
    for k, src in enumerate(FILES):
        for edge, (gap, pred, obs) in zip(["on", "off"], metrics(p[use], k)):
            for j, i in enumerate(use):
                _, timing, kind, _ = labels[i]
                checks.append(
                    dict(
                        source=src,
                        timing=timing,
                        kind=kind,
                        edge=edge,
                        line_ms=obs,
                        model_ms=pred[j],
                        dense_max_pp=gap[j],
                    )
                )
    save("comparison.csv", fits)
    save("lines.csv", lines)
    save("durations.csv", checks)


def run():
    labels, m, init, active = zip(*jobs())
    m, init, active = map(np.array, (m, init, active))
    params, loss = fit(init, m, active, 23, 10, 0.08)
    idx = []
    for key in dict.fromkeys(x[:3] for x in labels):
        idx.append(
            min(
                (i for i, label in enumerate(labels) if label[:3] == key),
                key=lambda i: loss[i],
            )
        )
    best, err = fit(params[idx], m[idx], active[idx], 12, 14, 0.05)
    save(
        "starts.csv",
        [
            dict(
                train=x[0],
                timing=x[1],
                kind=x[2],
                seed=x[3],
                sse=e,
                selected=int(i in idx),
            )
            for i, (x, e) in enumerate(zip(labels, loss))
        ],
    )
    export([labels[i] for i in idx], m[idx], best)


if __name__ == "__main__":
    run()

"""009A/B. Profile nuisance power, cooling amplitude and common timing by least squares."""

import numpy as np
from scipy.stats import binom
from common import Trace, FILES, T_ON, T_OFF, advance, observe, save

SEED = 20261228
D = 0.30
Q = 2.8
AMP = 8.0
DS = np.round(np.r_[np.arange(0.04, 0.611, 0.01), np.arange(0.62, 1.201, 0.02)], 5)
SHIFTS = np.array([-1.0, -0.5, 0.0, 0.5, 1.0])
RATIOS = np.array(
    [
        0.2,
        0.3,
        0.4,
        0.5,
        0.6,
        0.7,
        0.8,
        0.9,
        1.0,
        1.1,
        1.2,
        1.3,
        1.4,
        1.5,
        1.6,
        1.8,
        2.0,
        2.5,
        3.0,
        4.0,
    ]
)
SIGMAS = (0.2, 0.5, 1.0)
NCAL = 4000
NVAL = 2000


def bank(tr, grid=DS, step=0.4, n=12, dt=0.05, offsets=SHIFTS):
    # Heat is nonlinear in q. Connect neighbouring forward solutions by segments.
    qs = np.arange(0, 10.001, step)
    d = np.repeat(grid, len(qs))
    h = advance(tr, "on", d, np.tile(qs, len(grid)), n=n, dt=dt, end=21)
    c = advance(tr, "off", grid, n=n, dt=dt, end=11)
    for shift in offsets:
        heat = 100 * observe(h, T_ON, shift).reshape(len(grid), len(qs), -1)
        cool = observe(c, T_OFF, shift)
        yield heat, cool


def profiles(y, model, grid=DS):
    # Each row is a synthetic shot. Project onto all heat segments, and onto
    # the nonnegative cooling ray at each D. The timing is shared by both.
    hot, cold = model
    a = hot[:, :-1].reshape(-1, len(T_ON))
    b = np.diff(hot, axis=1).reshape(a.shape)
    norm = (b * b).sum(1)
    front, tail = y[:, : len(T_ON)], y[:, len(T_ON) :]
    s = front @ b.T - (a * b).sum(1)
    x = np.clip(s / norm, 0, 1)
    eh = (a * a).sum(1) - 2 * (front @ a.T) + x * (x * norm - 2 * s)
    eh = eh.reshape(len(y), len(grid), -1).min(2)
    ec = (
        (-(np.maximum(tail @ cold.T, 0) ** 2) / (cold * cold).sum(1))
        .reshape(len(y), -1, len(grid))
        .min(1)
    )
    # Omit ||y||², common to all fits.
    i = eh.argmin(1)
    j = ec.argmin(1)
    return np.column_stack(((eh + ec).min(1), eh.min(1) + ec.min(1), grid[i], grid[j]))


def fit(y, models, grid=DS):
    ans = []
    for start in range(0, len(y), 256):
        batch = y[start : start + 256]
        allfits = np.stack([profiles(batch, m, grid) for m in models])
        idx = allfits[:, :, 1].argmin(0)
        split = allfits[idx, np.arange(len(batch))]
        ans.append(
            np.column_stack(
                (np.maximum(0, allfits[:, :, 0].min(0) - split[:, 1]), split[:, 2:])
            )
        )
    return np.vstack(ans)


def truth(tr, ratios=RATIOS, shape="gauss"):
    hot = advance(tr, "on", D, Q, n=24, dt=0.025, end=21)
    cold = advance(tr, "off", D * ratios, shape=shape, n=24, dt=0.025, end=11)

    def y(shift, h=2):
        return np.hstack(
            (
                np.repeat(100 * observe(hot, T_ON, shift, h), len(ratios), axis=0),
                AMP * observe(cold, T_OFF, shift, h),
            )
        )

    return y


def ci(k, n):
    z = 1.959964
    p = k / n
    center = (p + z * z / (2 * n)) / (1 + z * z / n)
    diff = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return center - diff, center + diff


def cutoff(scores):
    # Order statistic chosen to cover at least the 95th percentile, with
    # a one-sided calibration margin (Bonferroni over five offsets).
    idx = int(binom.ppf(0.99, len(scores), 0.95))
    return np.partition(scores, idx)[idx]


def score(out, cut, ratio):
    diff = out[:, 2] - out[:, 1]
    flag = out[:, 0] > cut
    hit = flag if ratio == 1 else flag & ((ratio - 1) * diff > 0)
    low, high = ci(hit.sum(), len(out))
    return dict(
        n=len(out),
        threshold=cut,
        flag=flag.mean(),
        success=hit.mean(),
        lo95=low,
        hi95=high,
        med_on=np.median(out[:, 1]),
        med_off=np.median(out[:, 2]),
        med_ratio=np.median(out[:, 2] / out[:, 1]),
        at_edge=np.mean(np.any((out[:, 1:] == DS[0]) | (out[:, 1:] == DS[-1]), axis=1)),
    )


def run():
    rng = np.random.default_rng(SEED)
    power = []
    null = []
    limits = []
    stress = []
    bias = []
    for src in FILES:
        tr = Trace(src)
        bankall = list(bank(tr))
        fixed = bankall[2:3]
        sample = truth(tr)
        zero = RATIOS.tolist().index(1.0)
        # Distinct training and validation draws. Reuse draws for comparisons.
        train = rng.normal(size=(NCAL, 17))
        eps = rng.normal(size=(NVAL, 17))
        for shift in SHIFTS:
            y = sample(shift)[zero : zero + 1]
            for method, models in [("fixed", fixed), ("profile", bankall)]:
                gain, on, off = fit(y, models)[0]
                bias.append(
                    dict(
                        source=src,
                        true_shift=shift,
                        method=method,
                        D_on=on,
                        D_off=off,
                        ratio=off / on,
                        gain=gain,
                    )
                )
        distort = truth(tr, np.ones(1), "tent")
        for sigma in SIGMAS:
            cal = [sample(t)[zero] + train * sigma for t in SHIFTS]
            cuts = [cutoff(fit(v, bankall)[:, 0]) for v in cal]
            known = cutoff(fit(cal[2], fixed)[:, 0])
            robust = max(cuts)
            for k, shift in enumerate(SHIFTS):
                y = sample(shift)[zero] + eps * sigma
                for method, models, cut in [
                    ("fixed", fixed, known),
                    ("profile", bankall, robust),
                ]:
                    null.append(
                        dict(
                            source=src,
                            true_shift=shift,
                            sigma=sigma,
                            method=method,
                            **score(fit(y, models), cut, 1.0),
                        )
                    )
            for label, base in [
                ("off_grid", sample(0.25)[zero]),
                ("box_3ms", sample(0, 3)[zero]),
                ("tent", distort(0)[0]),
            ]:
                stress.append(
                    dict(
                        source=src,
                        sigma=sigma,
                        case=label,
                        **score(fit(base + eps * sigma, bankall), robust, 1.0),
                    )
                )
            for method, models, cut, offsets in [
                ("known", fixed, known, [0.0]),
                ("profile", bankall, robust, [-1.0, 0.0, 1.0]),
            ]:
                for shift in offsets:
                    vals = []
                    for r, base in zip(RATIOS, sample(shift)):
                        stats = score(fit(base + eps * sigma, models), cut, r)
                        row = dict(
                            source=src,
                            sigma=sigma,
                            method=method,
                            true_shift=shift,
                            ratio=r,
                            **stats,
                        )
                        vals.append(row)
                        power.append(row)
                    for direction in [-1, 1]:
                        away = sorted(
                            [v for v in vals if (v["ratio"] - 1) * direction > 0],
                            key=lambda v: abs(v["ratio"] - 1),
                        )

                        def threshold(key):
                            return next(
                                (
                                    v["ratio"]
                                    for j, v in enumerate(away)
                                    if min(x[key] for x in away[j:]) >= 0.80
                                ),
                                "",
                            )

                        limits.append(
                            dict(
                                source=src,
                                sigma=sigma,
                                method=method,
                                true_shift=shift,
                                direction=direction,
                                r80=threshold("success"),
                                r80_lower95=threshold("lo95"),
                            )
                        )
            print(src, sigma, known, robust, flush=True)
            for name, tab in [
                ("power", power),
                ("false_alarm", null),
                ("thresholds", limits),
                ("stress", stress),
                ("bias", bias),
            ]:
                save(name + ".csv", tab)


if __name__ == "__main__":
    run()

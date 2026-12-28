"""Profile the unknown heating amplitude at each D by equalising signed worst errors."""

import numpy as np
from data008 import FILES, Trace, D0, Q0, BEAM, T_ON, T_OFF, write
from model import advance, observe

GRID = np.unique(np.r_[np.arange(10, 361) * 0.005, D0, 2 / 3])
TOLS = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0)
CASES = dict(
    main={},
    fixed=dict(geometry="fixed"),
    material=dict(geometry="material"),
    late=dict(floor="late"),
    zero=dict(floor="zero"),
    preceding=dict(peak="preceding"),
    narrow=dict(beam=0.015 / (2 * np.sqrt(np.log(2)))),
    instant=dict(kind="instant"),
    two_samples=dict(kind="two"),
    center=dict(shift=1.0),
    start=dict(shift=2.0),
    lag=dict(shift=-1.0),
    cosine=dict(shape="cos"),
    tent=dict(shape="tent"),
    fixed_q=dict(fixed=True),
    width_minus=dict(scale=0.95),
    width_plus=dict(scale=1.05),
    window1=dict(h=1.0),
    window3=dict(h=3.0),
    phase05=dict(phase=0.5),
    phase10=dict(phase=1.0),
    phase15=dict(phase=1.5),
)


def errors(
    tr,
    ds,
    *,
    geometry="moving",
    floor="pre",
    peak="at0",
    beam=BEAM,
    kind="box",
    h=2.0,
    shift=0.0,
    shape="gauss",
    fixed=False,
    scale=1.0,
    phase=0.0,
    n=12,
    dt=0.05,
    steps=16,
    raw=False,
):
    on, off = T_ON + phase, T_OFF + phase
    on, off = on[on <= 20], off[off <= 10]
    bg, top = tr.bg[floor], tr.top[peak]
    obs_on, obs_off = tr("on", on), tr("off", off)
    opts = dict(geometry=geometry, beam=beam, n=n, dt=dt, scale=scale)

    def forward(edge, t, q):
        sol = advance(tr, edge, ds, q, shape=shape, **opts)
        return observe(sol, t, shift, h, kind)

    cold = bg + (top - bg) * forward("off", off, 0.0)

    def residual(q):
        r = bg + forward("on", on, q) - obs_on
        return r, r.max(axis=1) + r.min(axis=1)

    if fixed:
        q = np.full_like(ds, Q0)
        hot = residual(q)[0]
    else:
        # The true PDE is monotone in q by comparison. Bracket and bisect the balance.
        lo = np.zeros(len(ds))
        hi = 32 * ds + 3.0
        assert np.all(residual(hi)[1] > 0)
        assert np.max(bg - obs_on) + np.min(bg - obs_on) < 0
        for _ in range(steps):
            q = (lo + hi) / 2
            above = residual(q)[1] > 0
            hi = np.where(above, q, hi)
            lo = np.where(above, lo, q)
        q = (lo + hi) / 2
        hot, gap = residual(q)
        assert np.max(abs(gap)) < 0.00015
    if raw:
        return on, off, hot + obs_on, cold, q
    return 100 * np.max(abs(hot), axis=1), 100 * np.max(abs(cold - obs_off), axis=1), q


def ranges(ds, mask):
    inds = np.flatnonzero(mask)
    if not len(inds):
        return ""
    groups = np.split(inds, np.where(np.diff(inds) > 1)[0] + 1)
    return "|".join(f"{ds[g[0]]:.6f}..{ds[g[-1]]:.6f}" for g in groups)


def summarise(src, case, ds, on, off, q):
    both = np.maximum(on, off)
    i, j, k = on.argmin(), off.argmin(), both.argmin()
    b = np.where(ds == D0)[0][0]
    split = max(on[i], off[j])
    return dict(
        source=src,
        case=case,
        D_on=ds[i],
        D_off=ds[j],
        D_common=ds[k],
        e_on_pp=on[i],
        e_off_pp=off[j],
        e_separate_pp=split,
        e_common_pp=both[k],
        penalty_pp=both[k] - split,
        q_on=q[i],
        q_common=q[k],
        common_hot_pp=on[k],
        common_cold_pp=off[k],
        D0_hot_pp=on[b],
        D0_cold_pp=off[b],
        D0_common_pp=both[b],
    )


def run():
    summaries, intervals, curves, points = [], [], [], []
    for src in FILES:
        tr = Trace(src)
        cache = {}
        for case, opts in CASES.items():
            # Only the cooling solution changes if the initial profile or amplitude changes.
            key = tuple((k, v) for k, v in opts.items() if k not in ("shape", "peak"))
            if key in cache:
                a, q = cache[key]
                peak = tr.top[opts.get("peak", "at0")]
                u = observe(
                    advance(tr, "off", GRID, shape=opts.get("shape", "gauss")), T_OFF
                )
                b = 100 * np.max(
                    abs(tr.bg["pre"] + (peak - tr.bg["pre"]) * u - tr("off", T_OFF)),
                    axis=1,
                )
            else:
                a, b, q = errors(tr, GRID, **opts)
                cache[key] = a, q
            s = summarise(src, case, GRID, a, b, q)
            summaries.append(s)
            print(
                src,
                case,
                *[round(float(x), 4) for x in list(s.values())[2:10]],
                flush=True,
            )
            for tol in TOLS:
                intervals.append(
                    dict(
                        source=src,
                        case=case,
                        error_pp=tol,
                        on=ranges(GRID, a <= tol),
                        off=ranges(GRID, b <= tol),
                        common=ranges(GRID, np.maximum(a, b) <= tol),
                    )
                )
            curves.extend(
                dict(source=src, case=case, D=d, q=amp, e_on_pp=aa, e_off_pp=bb)
                for d, amp, aa, bb in zip(GRID, q, a, b)
            )
            if case == "main":
                ds = np.array([s["D_on"], s["D_off"], s["D_common"], D0])
                ton, toff, hot, cold, _ = errors(tr, ds, raw=True)
                for edge, t, p, k in [("on", ton, hot, 0), ("off", toff, cold, 1)]:
                    points.extend(
                        dict(
                            source=src,
                            edge=edge,
                            t_ms=h,
                            obs_pct=100 * v,
                            common_pct=100 * r[2],
                            split_pct=100 * r[k],
                            D0_pct=100 * r[3],
                        )
                        for h, v, r in zip(t, tr(edge, t), p.T)
                    )
            if case in ("main", "phase15"):
                write("joint.csv", summaries)
                write("intervals.csv", intervals)
                write("profiles.csv", curves)
                write("traces.csv", points)


if __name__ == "__main__":
    run()

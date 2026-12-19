"""Cycle 1 control calculations. From an installed Gardenia checkout run
python docs/novelty/revision_checks.py --out results/revision
Only the specified output directory is written. Times are seconds except
for the order tests and clock fits, which use milliseconds.
"""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import minimize_scalar

from gardenia.physics.mre import MREParameters, MagneticIsland
from eccd_inverse import X, Y, grid, labels

STOP = 0.001
CHANNELS = ("A0", "B0", "A1", "B1", "A2", "B2")
WIDTHS = sorted({float(w) for w, _, _ in labels})
assert len(WIDTHS) == 10 and WIDTHS[1] == 0.1247
assert [(float(w), float(d), p) for w, d, p in labels] == [
    (w, delta, p) for w in WIDTHS for delta in (0.0, 0.01, 0.02) for p in "AB"
]
XMS, YMS = np.rint([X, Y]).astype(int).reshape(2, 10, 6)
assert np.all(np.diff([XMS, YMS], axis=1) > 0)


def save(out, name, columns, rows):
    with (out / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)


def rate(model, equal):
    if not equal:
        return lambda w: model(0, w)
    # Replace only I_B(W) by I_A. The efficiency and overlap still use d_B(W).
    p = model.parameters
    ia = MagneticIsland(p, "A").diagnostics(STOP)["I_cd_A"]

    def rhs(w):
        r = model.diagnostics(w)
        return p.rs**2 * (
            r["D_class_per_m"] + r["D_bs_per_m"] + r["D_cd_per_m"] * ia / r["I_cd_A"]
        )

    return rhs


def passage(model, width, equal=False):
    rhs = rate(model, equal)

    def integrand(w):
        f = rhs(w)
        if f >= 0:
            raise ValueError("Non-shrinking trajectory")
        return -1 / f

    value, error = quad(
        integrand, STOP, width, points=[model.breakpoint], epsabs=1e-13, epsrel=1e-11
    )
    assert error < 1e-10
    return value


def direct(model, width, equal):
    rhs = rate(model, equal)

    def event(s, w):
        return w[0] - STOP

    event.terminal = True
    event.direction = -1
    sol = solve_ivp(
        lambda s, w: [rhs(max(STOP, w[0]))],
        (0, 0.2),
        [width],
        events=event,
        method="DOP853",
        max_step=2e-4,
        rtol=2e-11,
        atol=2e-13,
    )
    assert sol.success and sol.t_events[0].size == 1
    return sol.t_events[0][0]


def rms(v):
    return float(np.mean(np.square(v)) ** 0.5)


def controls(out):
    cases, summary, signed = [], [], []
    published = XMS / 1000
    for mode in ["local", "global"]:
        p = MREParameters(epsilon_mode=mode)
        tau = published[1, 0] / passage(MagneticIsland(p, "A"), WIDTHS[1])
        times = np.empty((10, 6))
        for i, w in enumerate(WIDTHS):
            for k, delta in enumerate([0.0, 0.01, 0.02]):
                a, b = [MagneticIsland(p, j, delta) for j in "AB"]
                ta, tb = tau * passage(a, w), tau * passage(b, w)
                times[i, 2 * k : 2 * k + 2] = ta, tb
                if mode == "local":
                    equal = tau * passage(b, w, True)
                    check = tau * (direct(a, w, False) - direct(b, w, True))
                    assert abs(check - (ta - equal)) < 1e-6
                    assert ta - equal > 0 if k == 2 else ta - equal < 0
                    cases.append([w, delta, ta, tb, equal, ta - tb, ta - equal, check])
        ratio = times[:, 0] / times[:, 1]
        target = published[:, 0] / published[:, 1]
        err = 100 * (ratio / target - 1)
        signed.extend(zip([mode] * 10, WIDTHS, target, ratio, err))
        summary.append(
            [mode, p.epsilon, tau, rms(err)]
            + [
                100 * rms(times[:, k : k + 2] / published[:, k : k + 2] - 1)
                for k in (0, 2, 4)
            ]
        )
    assert len(cases) == 30
    save(
        out,
        "equal_current.csv",
        "W0_m offset_m A_s B_s B_equal_s G_s G_equal_s G_equal_DOP853_s",
        cases,
    )
    save(
        out,
        "epsilon.csv",
        "mode epsilon tau_s ratio_rms_pct t0cm_rms_pct t1cm_rms_pct t2cm_rms_pct",
        summary,
    )
    save(
        out,
        "ratio_errors.csv",
        "mode W0_m published_ratio model_ratio signed_error_pct",
        signed,
    )


def order(out):
    # K[m,i] is the number of X rows before Y_i in merge m.
    i = np.arange(10)
    K = np.array(list(combinations(range(20), 10))) - i
    assert len(K) == 184756
    rows = []
    selections = [("all", list(range(6))), ("B0+A2", [1, 4])]
    selections.extend(
        ("omit_" + c, [k for k in range(6) if k != j]) for j, c in enumerate(CHANNELS)
    )
    for name, cols in selections:
        diff = (YMS[:, None, :] - XMS[None, :, :])[:, :, cols]
        # Both input sequences increase. The adjacent X rows on either side
        # therefore give the largest violations for each Y row.
        lo = np.c_[diff.max(2), np.full(10, -np.inf)][i, K].max(1)
        hi = np.c_[np.full(10, np.inf), diff.min(2)][i, K].min(1)
        c = np.clip((lo + hi) / 2, 0, 2000)
        e = np.maximum(0, np.maximum(lo - c, c - hi)) / 2
        m = e.argmin()
        rows.append([name, e[m], c[m], e[(K <= i).all(1)].min()])
    assert [r[1] for r in rows] == [51.75, 51.75, 51.75, 0, 51.75, 51.75, 0, 51.75]
    assert rows[0][2:] == [947.5, 101]
    save(out, "order.csv", "channels min_e_ms example_c_ms min_e_shrinking_ms", rows)
    clocks = []
    for name, corrected in [
        ("profile", YMS - [500, 1300] * 3),
        ("affine", 1.0043 * YMS - 1124),
    ]:
        gap = np.diff(np.stack([XMS, corrected], axis=1).reshape(20, 6), axis=0).min()
        assert gap > 0
        clocks.append((name, gap))
    save(out, "clock_checks.csv", "model smallest_adjacent_gap_ms", clocks)


def fits(out):
    w, d, r = grid(48)

    def T(g):
        den = g * d + r
        assert den.min() > 0
        return (w / den).sum(1).reshape(2, 60)

    initial = T(1)[0]
    rows = []
    for model, n in [
        ("fixed", 0),
        ("common", 1),
        ("profile", 2),
        ("channel", 6),
        ("affine", 1),
    ]:

        def fit(g):
            v = X + 2000 + T(g)[1] - initial
            design = np.eye(n)[np.arange(60) % n] if n else np.empty((60, 0))
            if model == "affine":
                design = np.column_stack((design, v))
            coef = np.linalg.lstsq(design, Y - v, rcond=None)[0]
            b = 1 + coef[-1] if model == "affine" else 1.0
            assert b > 0
            a = np.resize(coef[:n], 6) if n else np.zeros(6)
            return rms(v + design @ coef - Y), b, a

        opt = minimize_scalar(
            lambda g: fit(g)[0] ** 2,
            method="bounded",
            bounds=(0.8, 1.2),
            options={"xatol": 1e-12},
        )
        assert opt.success
        for kind, g in [("unit", 1.0), ("fitted", opt.x)]:
            residual, b, a = fit(g)
            rows.append([model, kind, g, b, residual, *a])
    save(
        out,
        "timing_fits.csv",
        "model gain_type g b rms_ms " + " ".join("a_" + c + "_ms" for c in CHANNELS),
        rows,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    dest = parser.parse_args().out
    dest.mkdir(parents=True, exist_ok=True)
    controls(dest)
    order(dest)
    fits(dest)

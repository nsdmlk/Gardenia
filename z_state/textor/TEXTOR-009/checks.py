"""Direct checks on the time-dependent model, profile search and saved tables."""

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtri
from common import FILES, T_ON, T_OFF, Trace, advance, observe, read, steady, save
from synthetic import fit, truth, bank
from evolution import forward, coeff, frames, TR, OBS
from compare import masks
from distinguish import power


def analytic():
    # A fixed-width first eigenmode with delayed transport. The exponent is
    # integrated by independent quadrature, not by the time-stepping scheme.
    from evolution import evolve, mesh

    class Fixed:
        def __call__(self, key, t):
            return np.full_like(t, 0.075, dtype=float)

        def segment(self, key, x, y):
            return np.array([x, y]), None

    import evolution

    orig = evolution.steady

    def single(pre, q, w, n):
        return np.tile(np.eye(1, n), (len(q), 1))

    TR.append(Fixed())
    evolution.steady = single
    try:
        p = np.array(
            [[0.32, 2.5, 0.8, 2.0, 0.0, 0.4], [0.31, 2.0, -0.7, 5.0, 0.0, 0.1]]
        )
        t, sol = evolve(2, "off", p, 12, 0.01)
        for i, (d, _, b, tau, _, a) in enumerate(p):
            for j in [15, 120, 320, 950]:
                integral = quad(
                    lambda s: d
                    * (0.075 / 0.11) ** a
                    * np.exp(b * (1 - np.exp(-s / tau))),
                    0,
                    t[j],
                )[0]
                expected = np.exp(-(np.pi**2) * integral * 0.001 / 0.075**2)
                assert abs(expected - sol[i, j]) < 1e-6
    finally:
        evolution.steady = orig
        TR.pop()
        mesh.cache_clear()
    p = np.array([[0.32, 2.7, 0.45, 0.0, 0.0, 0.0], [0.32, 2.7, 0.45, 2.0, 0.0, 0.0]])
    np.testing.assert_allclose(coeff(p, "off", 0, 0.075), [0.32 * np.exp(0.45), 0.32])
    np.testing.assert_allclose(coeff(p, "on", 0, 0.075), [0.32, 0.32 * np.exp(0.45)])


def baseline():
    p = np.array(
        [[0.308, 2.862745, 0.0, 0.0, 0.0, 0.0], [0.39, 3.0, 0.0, 3.0, 0.6, 0.0]]
    )
    actual = forward(p, 12, 0.05)
    for i, src in enumerate(FILES):
        tr = Trace(src)
        d, q = p[:, 0], p[:, 1]
        pre = steady(d, q, tr("woff", 0), 12)
        for edge, st, hi, x in [("on", T_ON, 21, None), ("off", T_OFF, 11, pre)]:
            sol = advance(tr, edge, d, q, n=12, dt=0.05, initial=x, end=hi)
            check = 100 * np.stack(
                [observe(sol, st, r)[j] for j, r in enumerate(p[:, 4])]
            )
            np.testing.assert_allclose(check, frames(sol, st, p[:, 4]), atol=1e-10)
            np.testing.assert_allclose(
                check,
                actual[:, i, :11] if edge == "on" else actual[:, i, 11:],
                atol=1e-9,
            )
        grid = np.array([0.18, 0.30, 0.39, 0.48])
        y = truth(tr, np.array([0.6, 1.0, 1.3, 1.6]))(0.5)
        result = fit(y, list(bank(tr, grid=grid)), grid)
        np.testing.assert_allclose(result[:, 1], 0.3)
        np.testing.assert_allclose(result[:, 2], grid)
        assert abs(result[1, 0]) < 1e-8 and np.all(result[[0, 2, 3], 0] > 0.05)


def tables():
    rows = read("comparison.csv")
    assert (
        len(rows) == 60
        and len(read("power.csv")) == 480
        and len(read("extended.csv")) == 86
    )
    p = np.array(
        [
            [float(r[k] or 0.0) for k in ["D", "q", "b", "tau_ms", "shift_ms", "a"]]
            for r in rows
        ]
    )
    residual = forward(p, 24, 0.025) - OBS
    fine = forward(p, 36, 0.0125)
    info = []
    for i, r in enumerate(rows):
        mask = masks()[r["train"]]
        for key, part in [("train_rmse", mask), ("test_rmse", ~mask)]:
            if part.any():
                assert (
                    abs(np.sqrt(np.mean(residual[i][part] ** 2)) - float(r[key])) < 1e-7
                )
        gap = np.max(abs(fine[i] - OBS - residual[i]))
        info.append(
            dict(
                train=r["train"], timing=r["timing"], kind=r["kind"], refined_gap_pp=gap
            )
        )
        assert gap < 0.005
    save("convergence.csv", info)
    print(
        "Maximum difference after refinement (pp)",
        max(v["refined_gap_pp"] for v in info),
    )
    for r in read("pair.csv"):
        assert abs(power(float(r["total_l2_pp"]), float(r["sigma80_pp"])) - 0.8) < 1e-12
        if r["frame_ms"] == "2.0" and r["extra_z"] == "0.0":
            assert 0.35 < float(r["power_02"]) < 0.38
    # Independently simulate the Gaussian optimal detector for the constructed pair.
    rng = np.random.default_rng(601)
    for src in FILES:
        x = np.array(
            [
                float(r["difference_pp"])
                for r in read("pair_signals.csv")
                if r["frame_ms"] == "2.0" and r["source"] == src
            ]
        )
        g = np.linalg.norm(x)
        u = rng.normal(size=(100000, len(x))) @ (x / g)
        assert abs(np.mean(u > ndtri(0.95)) - 0.05) < 0.003
        assert abs(np.mean(u + g / 0.2 > ndtri(0.95)) - power(g)) < 0.006
    for r in read("thresholds.csv"):
        s = [
            x
            for x in read("power.csv")
            if all(r[k] == x[k] for k in ["sigma", "true_shift", "source", "method"])
            and (float(x["ratio"]) - 1) * int(r["direction"]) > 0
        ]
        s.sort(key=lambda x: abs(float(x["ratio"]) - 1))
        for k, m in [("r80", "success"), ("r80_lower95", "lo95")]:
            expected = next(
                (
                    v["ratio"]
                    for j, v in enumerate(s)
                    if all(float(z[m]) >= 0.8 for z in s[j:])
                ),
                "",
            )
            assert r[k] == expected
    for r in read("false_alarm.csv"):
        if r["method"] == "profile":
            assert float(r["success"]) < 0.06
    assert len(read("grid.csv")) == 12 and len(read("bounds.csv")) == 6
    spatial = read("spatial.csv")
    assert len(spatial) == 16
    for r in spatial:
        assert (
            abs(
                float(r["success"])
                - float(r["center_success"])
                - float(r["paired_delta"])
            )
            < 1e-10
        )
        if r["ratio"] == "1.0":
            assert max(float(r["success"]), float(r["center_success"])) < 0.055
        elif r["sigma"] == "0.2" and r["shape"] == "gauss":
            assert float(r["paired_delta"]) > 0.6
    for r in read("summary.csv"):
        subset = [
            x for x in rows if x["timing"] == r["timing"] and x["kind"] == r["kind"]
        ]
        for field, folds in [
            ("skipped_pp", ["even", "odd"]),
            ("cross_pp", ["EPS", "thesis"]),
        ]:
            err = np.concatenate(
                [
                    residual[rows.index(x)][~masks()[x["train"]]]
                    for x in subset
                    if x["train"] in folds
                ]
            )
            assert len(err) == 34
            assert abs(np.sqrt(np.mean(err**2)) - float(r[field])) < 1e-7


if __name__ == "__main__":
    analytic()
    baseline()
    tables()
    print("All TEXTOR-009 checks passed.")

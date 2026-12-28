"""Independent finite differences/BDF and regression checks for TEXTOR-008."""

import numpy as np
from scipy.integrate import solve_ivp, solve_bvp, quad
from scipy.sparse import diags
from scipy.special import erf
from data008 import Trace, FILES, BEAM, T_ON, T_OFF, D0, write, rows
from cooling import outer_interval, faces, BETA
from model import advance, observe
from coupled import predicted
from fit import GRID, CASES, TOLS


def fd(tr, edge, d, q, segments=160, equilibrium=False):
    # Physical time in seconds. Evolve on half of the domain with Neumann at x=0.
    # Last state is an integral of the centre signal, for independent box means.
    stamps = T_ON if edge == "on" else T_OFF
    z = np.arange(segments) / segments
    ds = 1.0 / segments
    knots = tr.segment("w" + edge, 0.0, stamps[-1])[0]
    times = np.unique(np.r_[stamps, knots])
    widths = tr("w" + edge, times)
    u = np.zeros(segments + 1)
    if edge == "off":
        a = widths[0] / (2 * BEAM)

        def J(x):
            return x * np.sqrt(np.pi) / (2 * a) * erf(a * x) + np.expm1(
                -((a * x) ** 2)
            ) / (2 * a * a)

        u[:-1] = 1 - J(z) / J(1.0)
        if equilibrium:

            def stationary(coord, state):
                gain = q * (widths[0] / 2) ** 2 / (d * BEAM * np.sqrt(np.pi))
                load = np.exp(-((a * coord) ** 2)) * (1 - np.exp(-np.exp(8 * state[0])))
                return np.vstack((state[1], -gain * load))

            mesh = np.linspace(0, 1, 81)
            bvp = solve_bvp(
                stationary,
                lambda x, y: np.array([x[1], y[0]]),
                mesh,
                np.zeros((2, len(mesh))),
                tol=1e-9,
            )
            assert bvp.success
            u[:-1] = bvp.sol(z)[0]
    initial_center = u[0]
    history = [u[-1]]
    structure = diags(
        [1.0, 1.0, 1.0], [-1, 0, 1], shape=(segments + 1, segments + 1)
    ).tolil()
    structure[-1, :] = 0
    structure[-1, 0] = 1
    structure = structure.tocsc()
    for i, h in enumerate(np.diff(times) * 0.001):
        slope = (widths[i + 1] - widths[i]) / h

        def rhs(t, p):
            w = widths[i] + slope * t
            v = p[:-1]
            inside = np.r_[v[1], v, 0.0]
            gradient = (inside[2:] - inside[:-2]) / (2 * ds)
            lap = (inside[2:] + inside[:-2] - 2 * v) / ds**2
            dv = 4 * d / w**2 * lap + (slope / w) * z * gradient
            if edge == "on":
                b = np.exp(-((z * w / (2 * BEAM)) ** 2)) / (np.sqrt(np.pi) * BEAM)
                dv += q * b * (1 - np.exp(-np.exp(8 * v)))
            return np.r_[dv, v[0]]

        sol = solve_ivp(
            rhs, (0, h), u, method="BDF", jac_sparsity=structure, atol=2e-13, rtol=2e-9
        )
        assert sol.success
        u = sol.y[:, -1]
        history.append(u[-1])
    integrated = np.asarray(history)[np.searchsorted(times, stamps)]
    return np.r_[initial_center, np.diff(integrated) / 0.002]


def test_windows():
    t = np.array([0.0, 0.8, 2.0, 5.0])
    u = np.array([3 + 2 * t])
    stamps = np.array([-1.0, 0.0, 1.0, 3.0, 5.0])
    for kind in ["box", "two", "instant"]:
        out = observe((t, u), stamps, kind=kind)[0]
        exact = (
            3 + 2 * np.maximum(0, stamps)
            if kind == "instant"
            else 3 + (np.maximum(0, stamps) ** 2 - np.maximum(0, stamps - 2) ** 2) / 2
        )
        np.testing.assert_allclose(out, exact, atol=1e-12)
    for D in [0.1, 0.43, 1.58]:
        for t in [-1.0, 0.5, 2.0, 4.0]:
            low, high = 0.055, 0.078
            a = np.pi**2 * D * 0.001 / low**2
            b = np.pi**2 * D * 0.001 / high**2
            for side, fun in enumerate(
                [
                    lambda v: 1.0 if v <= 0 else BETA * np.exp(-a * v),
                    lambda v: min(1.0, 4 / np.pi * np.exp(-b * v)),
                ]
            ):
                got = faces(D, t, low, high)[side]
                val = (
                    quad(
                        fun, t - 2, t, points=[0.0, np.log(4 / np.pi) / b], epsabs=1e-13
                    )[0]
                    / 2
                )
                assert abs(got - val) < 1e-11
    lo, hi = outer_interval(
        np.array([0, 2]), np.array([0.14, 0.03]), 0.05, 0.14, 0.06, 0.06, 0.001
    )
    assert lo > hi


def test_model():
    for name in FILES:
        tr = Trace(name)
        for d in [0.15, 0.3, D0]:
            for g in ["fixed", "material"]:
                t, f = advance(tr, "off", d, geometry=g, shape="cos")
                for ix in range(1, len(t), 31):
                    k = (
                        np.pi**2 * 0.001 * t[ix] / tr("woff", 0.0) ** 2
                        if g == "fixed"
                        else tr.clock("woff", 0, t[ix])
                    )
                    assert abs(f[0, ix] - np.exp(-d * k)) < 5e-13
            # Centre bounds on a moving domain for a smooth, concave initial condition.
            p = observe(advance(tr, "off", d), T_OFF)[0]
            w = [tr.segment("woff", 0.0, z)[1] for z in T_OFF]
            lo = np.array([a.min() for a in w])
            hi = np.array([a.max() for a in w])
            low, high = faces(d, T_OFF, lo, hi)
            assert np.all(low <= p + 1e-6) and np.all(p <= high + 1e-6)
            dl, dh = outer_interval(T_OFF, p, 0.0, 1.0, lo, hi, 0.0)
            assert dl <= d <= dh
        # Manufactured heat response: one shared D, wrong D and deliberate split.
        ds = np.array([0.15, 0.3, 0.5])
        hot = observe(advance(tr, "on", ds, 2.8), T_ON)
        cold = observe(advance(tr, "off", ds), T_OFF)
        a = np.max(abs(hot - hot[1]), axis=1)
        for k in [1, 2]:
            b = np.max(abs(cold - cold[k]), axis=1)
            assert np.any((a < 1e-5) & (b < 1e-5)) == (k == 1)
        # Check that temperature is ordered in the power parameter on this sample.
        m = advance(tr, "on", 0.29, np.array([1.0, 2.0, 3.0, 4.0, 5.0]))[1]
        assert np.min(np.diff(m, axis=0)) >= -1e-12


def independent():
    checks = []
    for s in rows("joint.csv"):
        if s["case"] != "main":
            continue
        tr = Trace(s["source"])
        for d, q in [
            (float(s["D_common"]), float(s["q_common"])),
            (D0, 4.365363490834535),
        ]:
            for edge, t in [("on", T_ON), ("off", T_OFF)]:
                unit = 100 if edge == "on" else 100 * (tr.top["at0"] - tr.bg["pre"])
                a = observe(advance(tr, edge, d, q), t)[0]
                f = observe(advance(tr, edge, d, q, n=36, dt=0.0125), t)[0]
                reference = fd(tr, edge, d, q)
                err1 = unit * np.max(abs(a - f))
                err2 = unit * np.max(abs(f - reference))
                print(tr.name, d, edge, err1, err2, flush=True)
                assert err1 < 0.012 and err2 < 0.002
                checks.append(
                    dict(
                        source=tr.name,
                        D=d,
                        q=q,
                        edge=edge,
                        coarse_fine_pp=err1,
                        independent_pp=err2,
                    )
                )
    write("independent.csv", checks)
    res = []
    for src in FILES:
        tr = Trace(src)
        for edge in ["on", "off"]:
            w = [
                x
                for x in rows("witness.csv")
                if x["n"] == "24" and x["edge"] == edge and x["source"] == src
            ]
            d, q = float(w[0]["D"]), float(w[0]["q"])
            y = 100 * (tr.bg["pre"] + fd(tr, edge, d, q, equilibrium=True))
            err = max(abs(y - [float(x["pred_pct"]) for x in w]))
            obs = max(abs(y - [float(x["obs_pct"]) for x in w]))
            res.append(
                dict(source=src, edge=edge, D=d, q=q, independent_pp=err, line_pp=obs)
            )
            assert err < 0.002
    write("independent_shared.csv", res)


def test_results():
    widths = rows("widths.csv")
    assert len(widths) == 2 * len(FILES)
    assert max(float(r["max_mm"]) for r in widths if r["edge"] == "off") < min(
        float(r["min_mm"]) for r in widths if r["edge"] == "on"
    )
    table = rows("profiles.csv")
    assert len(table) == len(FILES) * len(CASES) * len(GRID)
    for s in rows("joint.csv"):
        tab = [r for r in table if (r["source"], r["case"]) == (s["source"], s["case"])]
        a, b = np.array([(float(r["e_on_pp"]), float(r["e_off_pp"])) for r in tab]).T
        assert abs(float(s["e_separate_pp"]) - max(min(a), min(b))) < 1e-11
        assert abs(float(s["e_common_pp"]) - min(np.maximum(a, b))) < 1e-11
        assert float(s["penalty_pp"]) >= 0
    assert len(rows("intervals.csv")) == len(CASES) * len(FILES) * len(TOLS)
    for x in rows("refinement.csv"):
        tr = Trace(x["source"])
        if x["case"] == "coupled" and int(x["n"]) == 24:
            values = predicted(
                tr, np.array([float(x["D"])]), np.array([float(x["q"])]), 24, 0.025
            )
            assert (
                abs(
                    100 * np.max(abs(values - np.r_[tr("on", T_ON), tr("off", T_OFF)]))
                    - float(x["e_common_pp"])
                )
                < 1e-8
            )
        if int(x["n"]) == 24:
            assert 1.5 < float(x["e_common_pp"]) < 2
    for n in ["12", "24"]:
        records = [r for r in rows("shared.csv") if r["n"] == n]
        upper = min(float(r["max_pp"]) for r in records)
        lower = min(float(r["heat_lower_pp"]) for r in records)
        assert 2.1 < lower < 2.2 and abs(upper - lower) < 0.001
        assert (
            max(abs(float(r["error_pp"])) for r in rows("witness.csv") if r["n"] == n)
            == upper
        )
    for x in rows("whole_line.csv"):
        assert float(x["D_left"]) < float(x["D"]) < float(x["D_right"])
    for x in rows("transfer.csv"):
        assert abs(float(x["error_pp"])) < 2


if __name__ == "__main__":
    test_windows()
    test_model()
    independent()
    test_results()
    print("All TEXTOR-008 checks passed.")

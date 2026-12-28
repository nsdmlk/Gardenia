"""Independent checks on synthetic assumptions and the boundary of the fit."""

import numpy as np
from common import FILES, Trace, save, read, T_OFF, advance, observe
from distinguish import power
from synthetic import AMP, D, truth, bank, fit, score
from compare import fit as solve
from evolution import LOW, HIGH, OBS, forward


def profiles():
    # A second pair with smooth, concave initial profiles and a full grid check.
    smooth = []
    control = []
    for src in FILES:
        tr = Trace(src)
        ref = AMP * observe(
            advance(tr, "off", D * np.array([1.1, 1.2, 1.3]), n=48, dt=0.0125, end=10),
            T_OFF,
        )
        for beam in [0.003, 0.005, 0.0075, 0.010, 0.012, 0.015, 0.01904]:
            alt = AMP * observe(
                advance(tr, "off", D, beam=beam, n=48, dt=0.0125, end=10), T_OFF
            )
            for ratio, gap in zip([1.1, 1.2, 1.3], np.linalg.norm(alt - ref, axis=1)):
                smooth.append(
                    dict(
                        source=src,
                        ratio=ratio,
                        initial_load_width_mm=1000 * beam,
                        l2_pp=gap,
                        power_02=power(gap),
                    )
                )
        grid = np.arange(8, 161) * 0.005
        models = list(bank(tr, grid=grid, step=0.2, offsets=[0.0]))
        rng = np.random.default_rng(33128)
        eps = rng.normal(size=(2000, 17)) * 0.2
        # Same threshold as main analysis, sensitivity of decisions to grid refinement.
        cut = float(
            next(
                r["threshold"]
                for r in read("power.csv")
                if r["source"] == src and r["method"] == "known" and r["sigma"] == "0.2"
            )
        )
        for shift in [-1.0, 0.0, 1.0]:
            for ratio, base in zip([1.0, 1.3], truth(tr, np.array([1.0, 1.3]))(shift)):
                ans = fit(base + eps, models, grid)
                gain, on, off = fit(base[None, :], models, grid)[0]
                result = score(ans, cut, ratio)
                result["at_edge"] = np.mean(
                    np.any((ans[:, 1:] == grid[0]) | (ans[:, 1:] == grid[-1]), axis=1)
                )
                control.append(
                    dict(
                        source=src,
                        shift=shift,
                        ratio=ratio,
                        clean_on=on,
                        clean_off=off,
                        **result,
                    )
                )
    save("smooth.csv", smooth)
    save("grid.csv", control)


def boundary():
    # Stress test: relax search limits for full-data combined fits. Keep time offset bound.
    ps = []
    labels = []
    for row in read("comparison.csv"):
        if row["train"] == "all" and row["kind"] == "width_memory":
            for tau, b in [
                (float(row["tau_ms"]), float(row["b"])),
                (2.0, 1.6),
                (20.0, -1.0),
            ]:
                ps.append(
                    [
                        float(row["D"]),
                        float(row["q"]),
                        b,
                        tau,
                        float(row["shift_ms"]),
                        float(row["a"]),
                    ]
                )
                labels.append(row["timing"])
    prev = LOW.copy(), HIGH.copy()
    try:
        LOW[2] = -2.2
        HIGH[:4] = [1.5, 12.0, 2.2, 60.0]
        active = np.ones_like(ps, dtype=bool)
        active[:, 4] = np.array(labels) == "fit"
        p, _ = solve(
            np.array(ps),
            np.ones((len(ps), *OBS.shape), dtype=bool),
            active,
            32,
            12,
            0.05,
        )
    finally:
        LOW[:], HIGH[:] = prev
    err = np.sqrt(np.mean((forward(p, 24, 0.025) - OBS) ** 2, axis=(1, 2)))
    save(
        "bounds.csv",
        [
            dict(
                timing=label,
                start=j % 3,
                D=v[0],
                q=v[1],
                b=v[2],
                tau_ms=v[3],
                shift_ms=v[4],
                a=v[5],
                rmse=e,
            )
            for j, (label, v, e) in enumerate(zip(labels, p, err))
        ],
    )


if __name__ == "__main__":
    profiles()
    boundary()

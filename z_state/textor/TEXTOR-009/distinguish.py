"""009B/D. Two simple Gaussian laws and a prospective spatial measurement."""

import numpy as np
from scipy.special import ndtr, ndtri, erf
from common import Trace, FILES, BEAM, advance, observe, save, read
from synthetic import D, AMP
from evolution import KINDS


def power(distance, sigma=0.2, alpha=0.05):
    return ndtr(ndtri(alpha) + distance / sigma)


def gauss_profile(z, w):
    # Normalized stationary solution for a linear Gaussian heat source.
    a = w / (2 * BEAM)

    def j(x):
        return np.sqrt(np.pi) / (2 * a) * x * erf(a * x) + np.expm1(-((a * x) ** 2)) / (
            2 * a * a
        )

    return 1 - j(z) / j(1.0)


def experiment():
    rows = []
    signals = []
    for src in FILES:
        tr = Trace(src)
        w = tr("woff", 0)
        for n, dt in [(24, 0.025), (48, 0.0125), (96, 0.00625)]:
            h0 = advance(tr, "off", D, shape="tent", n=n, dt=dt, end=10)
            h1 = advance(tr, "off", D * 1.3, shape="gauss", n=n, dt=dt, end=10)
            for h in [2.0, 1.0, 0.5]:
                st = np.arange(0, 10.001, h)
                a = AMP * observe(h0, st, h=h)[0]
                b = AMP * observe(h1, st, h=h)[0]
                gap = np.linalg.norm(b - a)
                if n == 96:
                    for t, v0, v1 in zip(st, a, b):
                        signals.append(
                            dict(
                                source=src,
                                frame_ms=h,
                                t_ms=t,
                                constant_tent=v0,
                                jump_gaussian_source=v1,
                                difference_pp=v1 - v0,
                            )
                        )
                for z in [0.0, 0.5]:
                    extra = AMP * (gauss_profile(z, w) - (1 - z))
                    dist = np.hypot(gap, extra)
                    rows.append(
                        dict(
                            source=src,
                            modes=n,
                            dt_ms=dt,
                            frame_ms=h,
                            extra_z=z,
                            extra_gap_pp=extra,
                            central_l2_pp=gap,
                            total_l2_pp=dist,
                            power_02=power(dist),
                            power_05=power(dist, 0.5),
                            sigma80_pp=dist / (ndtri(0.8) - ndtri(0.05)),
                            repeats80=int(
                                np.ceil((0.2 * (ndtri(0.8) - ndtri(0.05)) / dist) ** 2)
                            ),
                        )
                    )
    save("pair.csv", rows)
    save("pair_signals.csv", signals)


def summary():
    records = read("comparison.csv")
    out = []
    for timing in ("fixed", "fit"):
        for kind in KINDS:
            x = {
                r["train"]: r
                for r in records
                if r["timing"] == timing and r["kind"] == kind
            }

            def pooled(weights):
                return np.sqrt(
                    sum(w * float(x[k]["test_rmse"]) ** 2 for k, w in weights.items())
                    / sum(weights.values())
                )

            u = x["all"]
            out.append(
                dict(
                    timing=timing,
                    kind=kind,
                    fit_pp=u["rmse"],
                    max_pp=u["max_pp"],
                    skipped_pp=pooled(dict(even=16, odd=18)),
                    cross_pp=pooled(dict(EPS=17, thesis=17)),
                    even_test=x["odd"]["test_rmse"],
                    odd_test=x["even"]["test_rmse"],
                    min_b=min(float(t["b"]) for t in x.values()),
                    max_b=max(float(t["b"]) for t in x.values()),
                )
            )
    save("summary.csv", out)


if __name__ == "__main__":
    experiment()
    summary()

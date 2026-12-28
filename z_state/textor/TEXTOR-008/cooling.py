"""008A. Necessary bounds on a central thermal signal with a bounded initial shape."""

import numpy as np
from data008 import FILES, Trace, SRC, write, rows, T_ON, T_OFF

PI = np.pi
BETA = 8 / PI**2
LAG = np.log(4 / PI)


def faces(d, t, width_min, width_max, h=2.0, box=True):
    """Conservative first-term lower/upper envelopes. Zero time follows the switch."""
    a = PI**2 * d * 0.001 / width_min**2
    b = PI**2 * d * 0.001 / width_max**2
    t = np.asarray(t, float)
    if h == 0 or not box:
        lo = np.where(t <= 0, 1.0, BETA * np.exp(-a * np.maximum(0.0, t)))
        return lo, np.exp(-np.maximum(0.0, b * np.maximum(0.0, t - h) - LAG))

    # Exact box integrals of these envelopes, including any pre-switch part.
    def mean_exp(rate, start):
        length = np.clip(t - start, 0.0, h)
        term = -np.expm1(-rate * length) / rate
        return length, np.exp(-rate * np.maximum(t - h - start, 0.0)) * term

    left, integ = mean_exp(a, 0.0)
    right, up = mean_exp(b, LAG / b)
    return (h - left + BETA * integ) / h, (h - right + up) / h


def outer_interval(t, y, bg, top, low_w, high_w, eps, h=2.0, box=True):
    """Invert the worst signed violation on both sides. (inf,-inf) denotes impossibility."""
    if top <= bg or np.any(y + eps < bg - 1e-14) or np.any(y - eps > top + 1e-14):
        return np.inf, -np.inf

    def excess(d, side):
        env = faces(d, t, low_w, high_w, h, box)[side]
        return np.max((1 - 2 * side) * (bg + (top - bg) * env - y)) - eps

    ans = []
    for side in (0, 1):
        lo, hi = 1e-10, 1e6
        a, b = excess(lo, side), excess(hi, side)
        if a <= 1e-14 and b <= 1e-14:
            ans.append(0.0 if side == 0 else np.inf)
        elif a > 1e-14 and b > 1e-14:
            return np.inf, -np.inf
        else:
            # Equality is feasible. A pre-switch frame can give a whole zero plateau.
            for _ in range(64):
                mid = 0.5 * (lo + hi)
                ok = excess(mid, side) <= 1e-14
                if ok == (side == 0):
                    hi = mid
                else:
                    lo = mid
            ans.append(hi if side == 0 else lo)
    return tuple(ans)


def bounds():
    for src in FILES:
        tr = Trace(src)
        for shift in [0.0, -1.0, 1.0]:
            t = T_OFF + shift
            y = tr("off", T_OFF)
            # Domains nested over [0, frame end]. The control assumes fixed W(0).
            w = [tr.segment("woff", 0, max(0, z))[1] for z in t]
            for motion in ("moving", "fixed"):
                low = np.array([v.min() if motion == "moving" else v[0] for v in w])
                high = np.array([v.max() if motion == "moving" else v[0] for v in w])
                for bg, b in tr.bg.items():
                    for top, peak in tr.top.items():
                        for op, h, box in [
                            ("box", 2.0, True),
                            ("any", 2.0, False),
                            ("instant", 0.0, False),
                        ]:
                            for pp in (0.0, 0.5, 1.0, 1.5, 2.0):
                                a, z = outer_interval(
                                    t, y, b, peak, low, high, pp / 100, h, box
                                )
                                yield dict(
                                    source=src,
                                    geometry=motion,
                                    end_shift_ms=shift,
                                    operator=op,
                                    floor=bg,
                                    peak=top,
                                    error_pp=pp,
                                    D_lower=a,
                                    D_upper=z,
                                    nonempty=int(a <= z and a < np.inf and z > 0),
                                )


def widths():
    """Compare exact ranges on the piecewise-linear traces, including all knots."""
    for source in FILES:
        tr = Trace(source)
        for edge, times in [("on", T_ON), ("off", T_OFF)]:
            t, w = tr.segment("w" + edge, times[0], times[-1])
            yield dict(
                source=source,
                edge=edge,
                start_ms=t[0],
                end_ms=t[-1],
                min_mm=1000 * w.min(),
                max_mm=1000 * w.max(),
                start_mm=1000 * w[0],
                at_4_ms_mm=1000 * tr("w" + edge, 4.0),
            )


def clocks():
    for r in rows(SRC / "times.csv"):
        if r["reference"] not in ("at0", "max20") or r["baseline"] == "zero":
            continue
        tr = Trace(r["source"])
        name = "won" if r["edge"] == "rise" else "woff"
        t10, t90 = float(r["t10"]), float(r["t90"])
        w = tr(name, 0.0)
        yield dict(
            source=tr.name,
            edge=r["edge"],
            floor=r["baseline"],
            t10_ms=t10,
            t90_ms=t90,
            W0_mm=w * 1000,
            W10_mm=tr(name, t10) * 1000,
            W90_mm=tr(name, t90) * 1000,
            frozen_proxy=np.log(9) * w**2 / (PI**2 * 0.001 * (t90 - t10)),
            moving_proxy=np.log(9) / tr.clock(name, t10, t90),
        )


if __name__ == "__main__":
    write("widths.csv", widths())
    write("outer.csv", bounds())
    write("clocks.csv", clocks())

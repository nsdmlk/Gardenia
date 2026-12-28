"""Moving-boundary heat equation of 008, with time-dependent scalar diffusivity."""

import numpy as np
from functools import lru_cache
from common import FILES, Trace, T_ON, T_OFF, BEAM, basis, phi, steady, data

TR = [Trace(s) for s in FILES]
OBS = np.stack([data(tr) for tr in TR])
TIMES = np.r_[T_ON, T_OFF]
KINDS = ("constant", "width", "switch", "memory", "width_switch", "width_memory")
# columns d, q, log ratio, tau in ms, offset in ms, width exponent
LOW = np.array([0.08, 0.6, -1.6, 0.5, -1.0, -1.6])
HIGH = np.array([0.90, 7.0, 1.6, 20.0, 1.0, 1.6])


def coeff(p, edge, t, w):
    # tau=0 denotes an instantaneous response, tau>0 denotes relaxation
    d, _, b, tau, _, exponent = p.T
    decay = np.exp(-t / np.maximum(0.5, tau))
    lag = decay if edge == "on" else 1 - decay
    factor = np.where(tau == 0, float(edge == "off"), lag)
    return d * np.exp(b * factor + exponent * np.log(w / 0.11))


@lru_cache(None)
def mesh(src, edge, n, dt):
    tr = TR[src]
    end = 21.0 if edge == "on" else 11.0
    knots = tr.segment("w" + edge, 0, end)[0]
    t = np.concatenate(
        [
            np.linspace(a, b, int(np.ceil((b - a) / dt)), endpoint=False)
            for a, b in zip(knots[:-1], knots[1:])
        ]
        + [np.array([end])]
    )
    w = tr("w" + edge, t)
    x, k, mat, proj, drift = basis(n)
    mid = (w[:-1] + w[1:]) / 2
    speed = np.diff(w) / np.diff(t)

    def beam(v):
        return np.exp(-((0.5 * v[:, None] * x / BEAM) ** 2)) * (
            0.001 / (np.sqrt(np.pi) * BEAM)
        )

    return t, w, mid, speed, beam(w[:-1]), beam(mid), 4e-3 * k**2, mat, proj, drift


def evolve(src, edge, p, n=10, dt=0.08):
    t, w, mid, speed, b0, bm, k2, mat, proj, drift = mesh(src, edge, n, dt)
    d, q, _, _, _, exponent = p.T
    hot = edge == "on"
    # Local equilibrium immediately BEFORE switch-off has Z=1 and heater on.
    pre = d * np.exp(exponent * np.log(w[0] / 0.11))
    a = np.zeros((len(d), n)) if hot else steady(pre, q, w[0], n)
    out = np.empty((len(d), len(t)))
    out[:, 0] = a.sum(1)

    def rhs(z, v, beam):
        f = (z @ drift) * v
        if hot:
            f += q[:, None] * ((phi(z @ mat) * beam) @ proj)
        return f

    for j, h in enumerate(np.diff(t)):
        m = mid[j]
        dh = coeff(p, edge, t[j] + h / 4, (w[j] + m) * 0.5)
        z = -dh[:, None] * k2 * (0.5 * h / (w[j] * m))
        e = np.expm1(z)
        y = (1 + e) * a + (0.5 * h * e / z) * rhs(a, speed[j] / w[j], b0[j])
        df = coeff(p, edge, t[j] + h / 2, m)
        z = -df[:, None] * k2 * (h / (w[j] * w[j + 1]))
        e = np.expm1(z)
        a = (1 + e) * a + (h * e / z) * rhs(y, speed[j] / m, bm[j])
        out[:, j + 1] = a.sum(1)
    if not np.isfinite(out).all():
        raise ArithmeticError("Integration failed")
    return t, out


def frames(sol, stamps, delta):
    # Vectorised exact box integral for different offsets in each row.
    t, u = sol
    tot = np.column_stack(
        [np.zeros(len(u)), np.cumsum(0.5 * (u[:, 1:] + u[:, :-1]) * np.diff(t), axis=1)]
    )
    ii = np.arange(len(delta))[:, None]

    def area(s):
        j = np.searchsorted(t, s, side="right").clip(1, len(t) - 1) - 1
        v = s - t[j]
        return (
            tot[ii, j]
            + u[ii, j] * v
            + 0.5
            * (np.maximum(s, 0) - t[j]) ** 2
            * (u[ii, j + 1] - u[ii, j])
            / (t[j + 1] - t[j])
        )

    s = stamps[None, :] + delta[:, None]
    return 50 * (area(s) - area(s - 2))


def forward(p, n=10, dt=0.08):
    return np.stack(
        [
            np.hstack(
                [
                    frames(evolve(i, edge, p, n, dt), st, p[:, 4])
                    for edge, st in [("on", T_ON), ("off", T_OFF)]
                ]
            )
            for i in range(2)
        ],
        axis=1,
    )


def metrics(p, src, n=24, dt=0.025):
    out = []
    for e, times in [("on", T_ON), ("off", T_OFF)]:
        tt = np.arange(0, times[-1] + 0.005, 0.01)
        sol = evolve(src, e, p, n, dt)
        y = frames(sol, tt, p[:, 4])
        z = 100 * (TR[src](e, tt) - TR[src].bg["pre"])

        def dur(a):
            s = a / a.max(axis=1, keepdims=True) if e == "on" else 1 - a / a[:, :1]

            def cross(h):
                j = (s >= h).argmax(1)
                i = np.arange(len(a))
                r = np.maximum(j - 1, 0)
                with np.errstate(divide="ignore", invalid="ignore"):
                    return np.where(
                        j == 0,
                        np.where(s[:, 0] >= h, 0, np.nan),
                        tt[r] + 0.01 * (h - s[i, r]) / (s[i, j] - s[i, r]),
                    )

            return cross(0.9) - cross(0.1)

        out.append((np.max(abs(y - z), 1), dur(y), dur(z[None, :])[0]))
    return out

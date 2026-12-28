"""008B. Cosine Galerkin solver on the observed moving interval. Times in ms."""

from functools import lru_cache
import numpy as np
from scipy.special import roots_legendre, erf
from scipy.integrate import cumulative_trapezoid
from data008 import BEAM


@lru_cache(maxsize=None)
def basis(n):
    # Even cosines normalised on [-1,1]. Integrate on the positive half by symmetry.
    z, weight = roots_legendre(max(48, 3 * n))
    x, modes = (1 + z) / 2, np.pi * (np.arange(n) + 0.5)
    mat = np.cos(np.outer(modes, x))
    project = (mat * weight).T.copy()
    drift = (-modes[:, None] * x * np.sin(np.outer(modes, x))) @ project
    return x, modes, mat, project, drift


def starting(shape, width, beam, modes, mat, project, x):
    if shape == "cos":
        return np.eye(1, len(modes))[0]
    if shape == "tent":
        return 2 / modes**2
    if shape == "flat":
        return 2 * np.sin(modes) / modes
    if shape != "gauss":
        raise ValueError(shape)
    # Two integrations of -v'' = exp(-a² x²), zero slope at 0, v(1) = 0.
    a = width / (2 * beam)
    norm = np.sqrt(np.pi) / (2 * a) * erf(a) + np.expm1(-a * a) / (2 * a * a)
    return (np.exp(-((a * x) ** 2)) @ project) / (modes**2 * norm)


def phi(z):
    return -np.expm1(-np.exp(np.minimum(8 * z, 10)))


def advance(
    tr,
    edge,
    ds,
    q=0.0,
    geometry="moving",
    shape="gauss",
    beam=BEAM,
    n=12,
    dt=0.05,
    end=None,
    scale=1.0,
    initial=None,
):
    """One row per (D, q). Exponential midpoint with exact average of 1/W² per step.

    'moving' is diffusion at fixed physical position. 'material' adds a physical
    stretching flow. 'fixed' freezes W(0). Return the excess at the centre.
    """
    if edge not in ("on", "off") or geometry not in ("moving", "fixed", "material"):
        raise ValueError("Unknown branch")
    d, power = np.broadcast_arrays(np.atleast_1d(ds), np.atleast_1d(q))
    if d.ndim != 1 or np.any(d <= 0) or np.any(power < 0) or dt <= 0 or scale <= 0:
        raise ValueError("Invalid inputs")
    end = end if end is not None else (24.0 if edge == "on" else 14.0)
    if geometry == "fixed":
        knots = np.array([0.0, end])
    else:
        knots = tr.segment("w" + edge, 0, end)[0]
    # Keep every digitization corner to handle jumps in W'.
    ts = np.concatenate(
        [
            np.linspace(a, b, int(np.ceil((b - a) / dt)), endpoint=False)
            for a, b in zip(knots[:-1], knots[1:])
        ]
        + [np.array([end])]
    )
    w = scale * tr("w" + edge, ts)
    if geometry == "fixed":
        w[:] = w[0]
    x, modes, mat, project, drift = basis(n)
    dlam = 4e-3 * d[:, None] * modes[None, :] ** 2
    if edge == "off":
        a = (
            np.tile(starting(shape, w[0], beam, modes, mat, project, x), (len(d), 1))
            if initial is None
            else np.asarray(initial)
        )
        assert a.shape == (len(d), n)
    else:
        a = np.zeros((len(d), n))
    qscale = power[:, None] * (0.001 / (np.sqrt(np.pi) * beam))

    def source(u, width, speed):
        rhs = (speed / width) * (u @ drift) if geometry == "moving" else 0.0
        if edge == "on":
            beam_x = np.exp(-((0.5 * width * x / beam) ** 2))
            rhs = rhs + qscale * ((phi(u @ mat) * beam_x) @ project)
        return rhs

    out = np.empty((len(d), len(ts)))
    out[:, 0] = (
        (a.sum(axis=1) if initial is not None else 1.0) if edge == "off" else 0.0
    )
    for j, h in enumerate(np.diff(ts)):
        w0, w1 = w[j], w[j + 1]
        mid = (w0 + w1) / 2
        speed = (w1 - w0) / h
        z = -dlam * (h * 0.5 / (w0 * mid))
        e = np.expm1(z)
        half = (1 + e) * a + (h * 0.5 * e / z) * source(a, w0, speed)
        z = -dlam * (h / (w0 * w1))
        e = np.expm1(z)
        a = (1 + e) * a + (h * e / z) * source(half, mid, speed)
        out[:, j + 1] = np.sum(a, axis=1)
    if not np.isfinite(out).all():
        raise FloatingPointError("Failed integration")
    return ts, out


def observe(solution, stamps, shift=0.0, h=2.0, kind="box"):
    """Use exact integrals of the interpolated numerical trace, including prehistory."""
    ts, u = solution[:2]
    t = np.atleast_1d(stamps) + shift
    if np.max(t) > ts[-1] + 1e-10 or h < 0:
        raise ValueError("Requested window outside model")

    def part(z, integral):
        k = np.searchsorted(ts, z, side="right").clip(1, len(ts) - 1) - 1
        v = np.maximum(z, 0) - ts[k]
        slope = (u[:, k + 1] - u[:, k]) / (ts[k + 1] - ts[k])
        if integral:
            return total[:, k] + u[:, k] * (z - ts[k]) + 0.5 * v**2 * slope
        return u[:, k] + v * slope

    if kind == "instant" or h == 0:
        return part(t, False)
    if kind == "two":
        return 0.5 * (part(t - 0.75 * h, False) + part(t - 0.25 * h, False))
    if kind != "box":
        raise ValueError(kind)
    total = cumulative_trapezoid(u, ts, axis=1, initial=0.0)
    return (part(t, True) - part(t - h, True)) / h

"""Paper 4. Measures on [0,1], equal-code pairs and decision bounds."""
from dataclasses import dataclass
from math import isfinite, pi
import numpy as np


@dataclass(frozen=True)
class Measure:
    """Normalised mixture of a linear density, the first mode and point masses."""
    tilt: float = 0.0
    mode: float = 0.0
    atoms: tuple[tuple[float, float], ...] = ()

    def __post_init__(self):
        if not -1 <= self.tilt <= 1 or not 0 <= self.mode <= 1:
            raise ValueError("Invalid tilt or first-mode mass")
        if any(not 0 <= x <= 1 or not 0 <= m <= 1 for x, m in self.atoms):
            raise ValueError("Invalid atom")
        if self.linear < 0:
            raise ValueError("Total mass exceeds one")

    @property
    def linear(self):
        return 1 - (self.mode + sum(m for _, m in self.atoms))

    def code(self, u, theta):
        """Exact (up to roundoff) for the piecewise linear interpolant.

        Integrate by parts with g(0-)=0. The atom at u=1 contributes
        through the endpoint term, and jumps at knots are counted once.
        """
        x, y = np.asarray(u, dtype=float), np.asarray(theta, dtype=float)
        if (x.ndim != 1 or len(x) < 2 or y.shape != x.shape or
                not np.isfinite(x).all() or not np.isfinite(y).all() or
                x[0] != 0 or x[-1] != 1 or (np.diff(x) <= 0).any()):
            raise ValueError("Need finite profiles on a strictly increasing [0,1] mesh")
        l, r = x[:-1], x[1:]
        # Average CDF over each segment. Stable for short segments.
        mid = (l+r)/2
        avg = self.linear*(mid + self.tilt*(mid-(l*l+l*r+r*r)/3))
        avg += self.mode*np.sin(pi*mid/2)*np.sinc((r-l)/4)
        for point, mass in self.atoms:
            avg += mass*np.clip((r-point)/(r-l), 0, 1)
        return float(y[-1]-np.diff(y)@avg)

    def plateau(self, a):
        """Moment of p_a = min(1,(1-u)/(1-a)), peak one."""
        if not 0 <= a < 1:
            raise ValueError("Require 0 <= a < 1")
        return self.code([0., 1.], [1., 0.]) if a == 0 else self.code(
            [0., a, 1.], [1., 1., 0.])


def matched_peak(measure, a, reference_peak=.009):
    """Match p_0 to p_a under the same measure."""
    mass = measure.plateau(a)
    if mass <= 0 or not 0 < reference_peak <= .009:
        raise ValueError("Uninformative measure or invalid peak")
    return reference_peak*measure.plateau(0)/mass


def worst_pair_excess(left, right):
    """Symmetric comparison, normalised by the smaller threshold."""
    left, right = np.asarray(left, float), np.asarray(right, float)
    if (left.shape != right.shape or not left.size or
            not np.isfinite([left, right]).all() or np.minimum(left, right).min() <= 0):
        raise ValueError("Need matching positive finite thresholds")
    return np.abs(left-right)/np.minimum(left, right)


def reversal_bound(left, right):
    """Lower bound for a continuous single scalar under the order assumptions."""
    err = worst_pair_excess(left, right)
    return float(min(np.max(err, where=np.greater(left, right), initial=0.),
                     np.max(err, where=np.less(left, right), initial=0.)))


def two_query_code(thresholds):
    """Optimal noiseless scalar for two possible queries under Theorem 2."""
    a = np.asarray(thresholds, dtype=float)
    if a.ndim == 0 or a.shape[-1] != 2 or not np.isfinite(a).all() or (a <= 0).any():
        raise ValueError("Expected two finite positive durations per profile")
    return np.exp(np.log(a).mean(axis=-1))


def admissible_tilts(margins, noise=0.):
    """Intersect strict inequalities intercept + slope * tilt > 2*noise.

    Each margin represents code(shorter) - code(longer).
    Return (lo, hi, lo_closed, hi_closed), or None for the empty set.
    """
    if not isfinite(noise) or noise < 0:
        raise ValueError("Invalid noise")
    margins = tuple(margins)
    lo, hi = -1., 1.
    for c, s in margins:
        if not isfinite(c) or not isfinite(s):
            raise ValueError("Invalid margin")
        if s > 0:
            lo = max(lo, (2*noise-c)/s)
        elif s < 0:
            hi = min(hi, (2*noise-c)/s)
        elif c <= 2*noise:
            return None
    if lo >= hi:
        return None
    # The interval is open at active constraints, even at ±1.
    return lo, hi, lo == -1 and all(c-s > 2*noise for c, s in margins), (
        hi == 1 and all(c+s > 2*noise for c, s in margins))

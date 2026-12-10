"""Independent implementation of the working MRE convention, TZ v1.2 §11.

D_* have units 1/m; W is the full width in metres, s=t/tau_r.
This reduced model is not a reconstruction of the authors' ray tracer.
"""
from dataclasses import dataclass
import math
import warnings

import numpy as np
from scipy.integrate import quad, IntegrationWarning

from gardenia.validation import finite_real, positive_real


@dataclass(frozen=True)
class MREParameters:
    R0_m: float = 6.2
    a_m: float = 1.9
    B0_T: float = 5.51
    q_s: float = 1.5
    m: int = 3
    beta_p: float = .5
    epsilon_mode: str = 'local'
    lengths_mode: str = 'unit_m'
    current_factor: float = 1.0
    offset_model: str = 'gaussian_at_rs'

    def __post_init__(self):
        for key in ('R0_m', 'a_m', 'B0_T', 'q_s', 'beta_p', 'current_factor'):
            object.__setattr__(self, key, positive_real(key, getattr(self, key)))
        if self.q_s != 1.5 or isinstance(self.m, bool) or self.m != 3:
            raise ValueError('Cycle 1B supports only m/n=3/2 and q_s=1.5')
        if self.a_m >= self.R0_m:
            raise ValueError('a_m must be less than R0_m')
        if self.epsilon_mode not in ('local', 'global') or self.lengths_mode not in ('unit_m', 'q_gradient'):
            raise ValueError('Unknown MRE convention')
        if self.current_factor not in (1.0, 2.0) or self.offset_model != 'gaussian_at_rs':
            raise ValueError('Unsupported current factor or offset model')

    @property
    def rs(self):
        return self.a_m / math.sqrt(6)

    @property
    def btheta(self):
        return self.rs * self.B0_T / (self.q_s * self.R0_m)

    @property
    def epsilon(self):
        return (self.rs if self.epsilon_mode == 'local' else self.a_m) / self.R0_m

    @property
    def lq(self):
        return 1.0 if self.lengths_mode == 'unit_m' else 1.5 * self.rs

    @property
    def lp(self):
        return self.lq


def profile(w, scenario):
    w = positive_real('W', w)
    if scenario == 'A':
        return 110200.0, .01904
    if scenario == 'B':
        return (0.8942 * w + .1088) * 1e6, .0079 * w + .0189
    raise ValueError('scenario must be A or B')


def efficiency(x):
    x = positive_real('W/d', x)
    blend = .3 * x if x < 2 else math.exp(-1 / x)
    return .07 * x*x + (.34 - .07 * x*x) * blend


@dataclass(frozen=True)
class MagneticIsland:
    parameters: MREParameters
    scenario: str
    offset_m: float = 0.0
    on: bool = True

    def __post_init__(self):
        if not isinstance(self.parameters, MREParameters) or self.scenario not in ('A', 'B'):
            raise ValueError('Invalid MRE parameters or scenario')
        offset = finite_real('offset_m', self.offset_m)
        if not 0 <= offset <= .02 or not isinstance(self.on, bool):
            raise ValueError('offset_m must be in [0, .02]; on must be bool')

    def diagnostics(self, w):
        w = positive_real('W', w)
        p = self.parameters
        j, d = profile(w, self.scenario)
        current = p.current_factor * math.pi**1.5 * p.rs * d * j
        eta = efficiency(w / d)
        overlap = math.exp(-(self.offset_m / d)**2)
        classical = -p.m / p.rs - w / (2.44 * p.a_m**2)
        bootstrap = math.sqrt(p.epsilon) * p.beta_p * (p.lq / p.lp) / w * (
            w*w / (w*w + (.01*p.rs)**2)
            + w*w / (w*w + 28*(.02*p.rs)**2) - (.015*p.rs/w)**2
        )
        cd = -(16 / math.pi) * (4*math.pi*1e-7) * p.lq * current * eta * overlap / (p.rs * p.btheta * w*w) if self.on else 0.0
        derivative = p.rs**2 * (classical + bootstrap + cd)
        return dict(j0_A_per_m2=j, d_m=d, I_cd_A=current, eta_cd=eta, overlap=overlap,
                    D_class_per_m=classical, D_bs_per_m=bootstrap, D_cd_per_m=cd,
                    dw_ds=finite_real('MRE derivative', derivative))

    def __call__(self, s, w):
        return self.diagnostics(w)['dw_ds']

    @property
    def breakpoint(self):
        return .03808 if self.scenario == 'A' else .0378 / (1 - .0158)


class ThresholdContinuation:
    """Numerical adapter, not a modification of the physical trajectory (§11.4)."""
    def __init__(self, model, w_stop_m):
        self.model = model
        self.w_stop_m = positive_real('w_stop_m', w_stop_m)
        self.calls_below_threshold = 0

    def __call__(self, s, w):
        w = finite_real('trial W', w)
        if w < self.w_stop_m:
            self.calls_below_threshold += 1
            return self.model(s, self.w_stop_m)
        return self.model(s, w)


def quadrature_time(model, settings):
    """Independent integration of 1/(-F), with a dense root diagnostic.

    Nonmonotone branches are explicitly unavailable, never integrated across
    an equilibrium. This is a numerical diagnostic, not a proof of F<0.
    """
    lo, hi = settings.w_stop_m, settings.w0_m
    cuts = [lo] + ([model.breakpoint] if lo < model.breakpoint < hi else []) + [hi]
    for a, b in zip(cuts[:-1], cuts[1:]):
        grid = np.linspace(a, b, 2049)
        for w in grid:
            if model(0, float(w)) >= 0:
                raise ValueError('Quadrature requires F(W)<0 throughout the interval')
    def integrand(w):
        f = model(0, w)
        if f >= 0:
            raise ValueError('Equilibrium/nondecreasing branch in quadrature')
        return -1 / f
    with warnings.catch_warnings():
        warnings.simplefilter('error', IntegrationWarning)
        return sum(quad(integrand, a, b, epsabs=1e-13, epsrel=1e-11, limit=200)[0]
                   for a, b in zip(cuts[:-1], cuts[1:]))

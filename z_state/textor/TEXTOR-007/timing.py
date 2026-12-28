"""Bracket timing suprema on piecewise-linear digitizations, with continuous shift and phase."""
import numpy as np
from dmax import SOURCES, curve, edges, envelope, write


def bracket(name, mode, c, step=.001, delta=0.):
    x, y = curve(name)
    best = {method: dict(lower=-np.inf, upper=-np.inf) for method in ('exp', 'tab')}
    # z = phase + shift (ms). For phase > 1 ms there is one less model frame.
    # The last graph frame drops out when z exceeds 2 ms on the longer grid.
    for left, right, phase_floor, count in [(-1, 2, 0, 9), (2, 3, 0, 8), (0, 4, 1, 8)]:
        base = 2 + 2*np.arange(count)
        knots = (x[:, None] - base).ravel()
        cuts = np.unique(np.r_[np.linspace(left, right, int(np.ceil((right-left)/step))+1),
                               knots[(knots > left) & (knots < right)]])
        # Ignore zero-width cells only. Closed endpoints relax any strict timing boundaries.
        a, b = cuts[:-1], cuts[1:]
        mid = (a+b)/2
        phase = np.maximum(mid - 2, phase_floor)
        if phase_floor == 1:
            phase = np.maximum(phase, 1 + 1e-10)
        # Avoid evaluating a witness rounded onto an excluded cell endpoint.
        ok = ((phase < 2) & (mid-phase >= -1) & (mid-phase <= 2)
              & (mid > left) & (mid < right))
        assert np.all(base[-1] + mid[ok] <= 20)
        assert np.all(base[-1] + phase[ok] <= 19)
        i, j = np.triu_indices(count, 1)
        def ratios(z):
            v = 1 + np.interp(base + z[:, None], x, y)
            return v[:, i]/v[:, j]
        r0, r1 = ratios(a), ratios(b)
        high = np.maximum(r0, r1)
        witness = ratios(mid[ok])
        if mode == 'both':
            high = np.minimum(1, np.minimum(high, 1/np.minimum(r0, r1)))
            witness = np.minimum(witness, 1/witness)
        factor = ((1+delta)/(1-delta))**2
        upper = edges(np.maximum(a-2, phase_floor)[:, None] + 2*i, high * factor, c)
        lower = edges(phase[ok, None] + 2*i, witness * factor, c)
        for method, u, lower_values in zip(best, upper[:2], lower[:2]):
            rec = best[method]
            rec['upper'] = max(rec['upper'], u.min(axis=1).max())
            point = lower_values.min(axis=1).argmax()
            value = lower_values[point].min()
            if value > rec['lower']:
                ph = phase[ok][point]
                rec.update(lower=value, phase_ms=ph, shift_ms=mid[ok][point]-ph)
    for method, data in best.items():
        assert data['upper'] >= data['lower'] - 1e-12
        yield dict(source=name, mode=mode, channel_pct=100*delta, method=method, **data)


if __name__ == '__main__':
    env = envelope()
    rows = [r for name in SOURCES for mode in ('rise', 'both')
            for noise in ([0., .002, .003] if mode == 'both' else [0.])
            for r in bracket(name, mode, env, delta=noise)]
    write('timing.csv', rows)

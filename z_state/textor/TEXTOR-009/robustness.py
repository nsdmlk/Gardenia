"""Stress controls for 009A/B. Separate calibration draws from all checks."""

import numpy as np
from common import FILES, Trace, advance, observe, T_OFF, save
from synthetic import DS, RATIOS, bank, truth, cutoff, fit, score


def run():
    rows = []
    rng = np.random.default_rng(590342)
    for src in FILES:
        tr = Trace(src)
        shifts = np.arange(-1, 1.01, 0.25)
        banks = list(bank(tr, offsets=shifts))
        tent = advance(tr, "off", DS, shape="tent", end=11.0)
        models = [
            (h, np.vstack([c, observe(tent, T_OFF, d)]))
            for d, (h, c) in zip(shifts, banks)
        ]
        rat = RATIOS
        zero = list(rat).index(1.0)
        base = truth(tr, rat)
        alt = truth(tr, rat, "tent")
        eps = 0.2 * rng.normal(size=(2000, 17))
        train = 0.2 * rng.normal(size=(4000, 17))
        # Targeted calibration in the two previously failing cases and reference.
        cases = [("reference", base(0)), ("quarter", base(0.25)), ("tent", alt(0))]
        cut = max(cutoff(fit(b[zero] + train, models)[:, 0]) for _, b in cases)
        for label, y in cases + [
            ("eighth", base(0.125)),
            ("unseen_cos", truth(tr, rat, "cos")(0)),
        ]:
            for r, v in zip(rat, y):
                if label not in ("reference", "tent") and r != 1.0:
                    continue
                rows.append(
                    dict(
                        source=src,
                        case=label,
                        ratio=r,
                        **score(fit(v + eps, models), cut, r),
                    )
                )
        print(src, cut, flush=True)
    save("extended.csv", rows)


if __name__ == "__main__":
    run()

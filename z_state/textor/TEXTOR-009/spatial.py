"""Prospective check: classify the initial shape from one extra channel, then refit."""

import numpy as np
from common import Trace, FILES, T_OFF, advance, observe, save
from synthetic import DS, AMP, bank, cutoff, truth, fit, score
from distinguish import gauss_profile


def run():
    rng = np.random.default_rng(98017)
    result = []
    for src in FILES:
        tr = Trace(src)
        fg = gauss_profile(0.5, tr("woff", 0.0))
        banks = list(bank(tr))
        cold = advance(tr, "off", DS, shape="tent", end=11.0)
        options = [
            banks,
            [
                (h, observe(cold, T_OFF, s))
                for s, (h, _) in zip([-1, -0.5, 0, 0.5, 1], banks)
            ],
        ]
        center_models = [(h, np.vstack([c, alt])) for (h, c), (_, alt) in zip(*options)]
        means = [
            truth(tr, np.array([1.0, 1.3]), shape)(0.0) for shape in ["gauss", "tent"]
        ]
        for sigma in [0.2, 0.5]:
            train = rng.normal(size=(4000, 18)) * sigma
            test = rng.normal(size=(2000, 18)) * sigma

            def apply(k, r, eps):
                y = means[k][r] + eps[:, :17]
                # t=0 box precedes switch-off. Estimate amplitude from that frame.
                side = AMP * (fg if k == 0 else 0.5) + eps[:, 17]
                tent = side < (fg + 0.5) * 0.5 * y[:, 11]
                out = np.empty((len(y), 3))
                for j in range(2):
                    idx = tent == j
                    if idx.any():
                        out[idx] = fit(y[idx], options[j])
                return out, np.mean(tent != k)

            center_cut = max(
                cutoff(fit(means[k][0] + train[:, :17], center_models)[:, 0])
                for k in [0, 1]
            )
            c = max(cutoff(apply(k, 0, train)[0][:, 0]) for k in [0, 1])
            for k in [0, 1]:
                for r, ratio in enumerate([1.0, 1.3]):
                    v, mis = apply(k, r, test)
                    center = fit(means[k][r] + test[:, :17], center_models)
                    cstats = score(center, center_cut, ratio)
                    joint = v[:, 0] > c
                    solo = center[:, 0] > center_cut
                    if r == 1:
                        joint &= v[:, 2] > v[:, 1]
                        solo &= center[:, 2] > center[:, 1]
                    diff = joint.astype(float) - solo
                    result.append(
                        dict(
                            source=src,
                            sigma=sigma,
                            shape=["gauss", "tent"][k],
                            ratio=ratio,
                            misclassified=mis,
                            center_threshold=center_cut,
                            center_success=cstats["success"],
                            paired_delta=diff.mean(),
                            paired_se=diff.std(ddof=1) / np.sqrt(len(diff)),
                            **score(v, c, ratio),
                        )
                    )
    save("spatial.csv", result)


if __name__ == "__main__":
    run()

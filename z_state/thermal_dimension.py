"""Thermal coordinate budget for the one-way Gardenia ECCD sensitivity model.

Run python3 -B z_state/thermal_dimension.py [--plot] from the repository root.
No downloaded data. The script writes a metrics table next to itself.
"""
import argparse
import csv
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline

from temperature_pair import (FAST, SLOW, MODES, OFF, ON, SOURCE_SCALE, TIMES,
                              WIDTH, Settings, beam_quadrature, probe, trajectory)

HERE = Path(__file__).resolve().parent
SETTINGS = Settings()
BUDGETS = (1, 5, 10, 25, 50, 100)  # nm, illustrative tolerances
EXTENDED = np.arange(1, 12, 2)


def profiles(count, modes, seed):
    """Sample cosine polynomials. Reject shapes that turn upwards on half the slab."""
    rng = np.random.default_rng(seed)
    angle = np.linspace(0, np.pi / 2, 513)
    basis = np.cos(np.outer(modes, angle))
    candidates = rng.uniform(-1, 1, (2 * count, len(modes))) / modes**2
    candidates[:, 0] = 1
    keep = np.all(np.diff(candidates @ basis, axis=1) <= 0, axis=1)
    shapes = candidates[keep][:count]
    if len(shapes) != count:
        raise ValueError("Too few monotonically decreasing shapes")
    peaks = rng.uniform(0.01, 0.08, (count, 1))
    return peaks * shapes / shapes.sum(axis=1, keepdims=True)


def beam(modes, settings, points=32):
    weights, standard = beam_quadrature(settings, points)
    if np.array_equal(modes, MODES):
        return weights, standard
    x, _ = np.polynomial.legendre.leggauss(len(weights))
    return weights, np.cos(np.outer(x, modes) * np.pi / 2)


def width_rates():
    """Tabulate both original MRE branches locally, in nm/us."""
    offsets = np.linspace(-80000, 10000, 41)
    rates = [[model(0, WIDTH + dx * 1e-9) * 1000 / probe.TAU for dx in offsets]
             for model in (OFF, ON)]
    return CubicSpline(offsets, np.array(rates).T, extrapolate=False)


def simulate(coefficients, modes, settings, *, refined=False, relaxation_us=None):
    """Propagate independent profiles in batches on a shared adaptive time mesh."""
    if settings.initial_current != 0:
        raise ValueError("This ensemble uses zero initial ECCD current")
    tau = np.broadcast_to(np.asarray(settings.relaxation if relaxation_us is None
                                     else relaxation_us, dtype=float), (len(coefficients),))
    if not np.all(np.isfinite(tau) & (tau > 0)):
        raise ValueError("Expected a positive thermal relaxation time per profile")
    weights, basis = beam(modes, settings, 128 if refined else 32)
    rates = width_rates()
    cold = -np.expm1(-settings.depth)
    off = solve_ivp(lambda t, y: rates(y)[..., 0], (0, TIMES[-1]), [0.],
                    t_eval=TIMES, rtol=1e-11, atol=1e-10)
    if not off.success:
        raise RuntimeError(off.message)
    results = []
    for start in range(0, len(coefficients), 100):
        batch = coefficients[start:start + 100]
        batch_tau = tau[start:start + len(batch), None]

        def rhs(t, state):
            fast, slow, displacement = state.reshape(3, -1)
            decay = np.exp(-modes**2 * t / batch_tau)
            theta = (batch * decay) @ basis.T
            fraction = -np.expm1(-settings.depth * np.exp(settings.sensitivity * theta))
            source = SOURCE_SCALE * (fraction @ weights) / cold
            if displacement.min() < rates.x[0] or displacement.max() > rates.x[-1]:
                raise ValueError("Width outside tabulated MRE range")
            base, driven = rates(displacement).T
            speed = base + (fast + slow) * (driven - base)
            return np.concatenate((-source - FAST * fast, source - SLOW * slow, speed))

        sol = solve_ivp(rhs, (0, TIMES[-1]), np.zeros(3 * len(batch)), t_eval=TIMES,
                        method="DOP853", rtol=1e-11 if refined else 1e-9,
                        atol=1e-13 if refined else 1e-11, max_step=(1 if refined else 2) / FAST)
        if not sol.success:
            raise RuntimeError(sol.message)
        results.append(off.y[0] - sol.y[-len(batch):])
    return np.vstack(results)


def check_reference(coefficients, settings, gains):
    """Cross-check against the original non-tabulated solver and 128 beam nodes."""
    off, _ = trajectory(np.zeros(3), settings, 0, TIMES, refined=True)
    errors = []
    for index in np.linspace(0, len(gains) - 1, 5, dtype=int):
        on, _ = trajectory(coefficients[index], settings, 1, TIMES, refined=True)
        errors.append(abs((off - on) * 1e9 - gains[index]))
    error = np.max(errors)
    if error > 1e-4:
        raise AssertionError(f"Reference discrepancy {error} nm")
    print(f"Max reference check on five profiles: {error:.3g} nm")


def coordinate_sets(modes, settings):
    """Rows are linear functionals of the initial profile coefficients."""
    weights, basis = beam(modes, settings)
    means = weights @ basis

    def response(t, horizon, n):
        dt = horizon - t
        kernel = np.expm1(-FAST * dt) / FAST - np.expm1(-SLOW * dt) / SLOW
        return kernel * np.exp(-n**2 * t / settings.relaxation)

    sensitivity = np.array([[quad(response, 0, horizon, args=(horizon, n))[0]
                             for n in modes] for horizon in TIMES]) * means
    sensitivity /= np.linalg.norm(sensitivity, axis=1, keepdims=True)
    _, singular, directions = np.linalg.svd(sensitivity, full_matrices=False)
    print("Normalized sensitivities:", sensitivity, "singular values:", singular)
    print("Common projections:", directions[:2])
    moments = np.array([means, -modes**2 * means, modes**4 * means])
    return {"modes": np.eye(len(modes))[:3], "moments": moments,
            "shared": directions}, sensitivity


def features(z):
    columns = [np.ones(len(z))]
    for degree in range(1, 4):
        for indices in combinations_with_replacement(range(z.shape[1]), degree):
            columns.append(np.prod(z[:, indices], axis=1))
    return np.column_stack(columns)


def predict(train, targets, observed, projection):
    """Same polynomial degree for every budget. Normalize only on training rows."""
    z = train @ projection.T
    mean, scale = z.mean(axis=0), z.std(axis=0)
    design = features((z - mean) / scale)
    coef = np.linalg.lstsq(design, targets, rcond=None)[0]
    return features((observed @ projection.T - mean) / scale) @ coef


def tune_one(train, targets, validation, valid_truth, sensitivity):
    """Search a grid of convex combinations, using only the validation set."""
    directions = sensitivity / sensitivity[:, :1]
    best_error = np.inf
    for i in range(41):
        for j in range(41 - i):
            row = np.array([i, j, 40 - i - j]) @ directions / 40
            predicted = predict(train, targets, validation, row[None, :])
            error = np.quantile(np.max(abs(valid_truth - predicted), axis=1), 0.95)
            if error < best_error:
                best_error, best_row = error, row
    print("Tuned row:", best_row, "validation joint P95 [nm]:", best_error)
    return best_row


def evaluate(train, targets, observations, projections, sensitivity):
    rows = []
    if train.shape[1] != len(MODES) or np.max(np.abs(train)) > 0.2:
        raise ValueError("Expected dimensionless profile amplitudes as training inputs")
    size = len(observations[0][1])
    draws = np.random.default_rng(271206).integers(0, size, (1000, size))
    for scenario, observed, truth in observations:
        def record(method, count, predicted):
            errors = np.abs(truth - predicted)
            relative = 100 * errors / truth
            for i, horizon in enumerate([*TIMES, 0]):
                # Horizon zero in this table denotes a maximum over the three horizons.
                e = errors[:, i] if horizon else errors.max(axis=1)
                pct = relative[:, i] if horizon else relative.max(axis=1)
                ci = np.quantile(np.quantile(e[draws], 0.95, axis=1), [0.025, 0.975])
                rows.append(dict(scenario=scenario, method=method, k=count,
                                 horizon_us=int(horizon) if horizon else "joint", mae_nm=e.mean(),
                                 p95_nm=np.quantile(e, 0.95), max_nm=e.max(),
                                 p95_pct=np.quantile(pct, 0.95), ci_low_nm=ci[0], ci_high_nm=ci[1]))

        record("constant", 0, targets.mean(axis=0))
        for method, directions in projections.items():
            for count in range(1, len(directions) + 1):
                record(method, count, predict(train, targets, observed, directions[:count]))
        # The one-coordinate sensor is allowed to change with the prediction horizon.
        tailored = [predict(train, targets[:, i], observed, row[None, :])
                    for i, row in enumerate(sensitivity)]
        record("per_horizon", 1, np.column_stack(tailored))
    return rows


def run():
    train = profiles(1000, MODES, 271201)
    # Keep the original exploratory sample separate from the final evaluation.
    validation = profiles(1000, MODES, 271202)
    test = profiles(1000, MODES, 271205)
    extended = profiles(1000, EXTENDED, 271203)
    targets = simulate(train, MODES, SETTINGS)
    valid_truth = simulate(validation, MODES, SETTINGS)
    truth = simulate(test, MODES, SETTINGS)
    check_reference(test, SETTINGS, truth)
    extra_truth = simulate(extended, EXTENDED, SETTINGS)
    refined = simulate(extended[::10], EXTENDED, SETTINGS, refined=True)
    print("Six-mode refinement on 100 profiles [nm]:", np.max(abs(refined - extra_truth[::10])))
    np.testing.assert_allclose(refined, extra_truth[::10], rtol=0, atol=1e-4)

    # Sixteen noiseless midpoint samples recover the first three amplitudes exactly
    # in both families by discrete cosine orthogonality.
    x = (np.arange(16) + 0.5) / 16
    sensors = np.cos(np.outer(x, MODES) * np.pi / 2)
    inverse = np.linalg.pinv(sensors)
    six_modes = np.cos(np.outer(x, EXTENDED) * np.pi / 2)
    observed_extra = extended @ six_modes.T @ inverse.T
    np.testing.assert_allclose(observed_extra, extended[:, :3], atol=1e-13)
    noise = np.random.default_rng(271204).normal(0, 0.001, (len(test), len(x)))
    noisy = test + noise @ inverse.T
    projections, sensitivity = coordinate_sets(MODES, SETTINGS)
    tuned = tune_one(train, targets, validation, valid_truth, sensitivity)
    projections["tuned"] = tuned[None, :]
    observations = [("test", test, truth), ("noise", noisy, truth),
                    ("extra_modes", observed_extra, extra_truth)]
    rows = evaluate(train, targets, observations, projections, sensitivity)
    # Isolate transport shift from profile shift. Use the same profiles at each rate.
    for name, tau in (("fast", 100.), ("slow", 10000.)):
        settings = Settings(relaxation=tau)
        shifted = simulate(test, MODES, settings)
        shifted_train = simulate(train, MODES, settings)
        new_projections, new_sensitivity = coordinate_sets(MODES, settings)
        shifted_valid = simulate(validation, MODES, settings)
        updated = tune_one(train, shifted_train, validation, shifted_valid, new_sensitivity)
        new_projections["nominal_sensor"] = tuned[None, :]
        new_projections["tuned"] = updated[None, :]
        frozen = [(name + "_frozen", test, shifted)]
        calibrated = [(name + "_calibrated", test, shifted)]
        rows.extend(evaluate(train, targets, frozen, projections, sensitivity))
        rows.extend(evaluate(train, shifted_train, calibrated, new_projections, new_sensitivity))
        observations.extend(frozen + calibrated)
    if not np.isfinite([r["max_nm"] for r in rows]).all():
        raise ValueError("Non-finite predictions")
    for scenario, _, _ in observations:
        if scenario.endswith("_frozen"):
            continue
        # An invertible basis change spans the same space of cubic polynomials.
        full = [r["p95_nm"] for r in rows if r["scenario"] == scenario
                and r["k"] == 3 and r["horizon_us"] == "joint"]
        np.testing.assert_allclose(full, full[0], atol=1e-6, rtol=0)
    with (HERE / "thermal_metrics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for scenario, _, _ in observations:
        print(scenario, "P95 absolute errors [nm], columns:", TIMES, "joint")
        for method, count in dict.fromkeys((r["method"], r["k"]) for r in rows
                                           if r["scenario"] == scenario):
            errors = [r["p95_nm"] for r in rows if r["scenario"] == scenario
                      and r["method"] == method and r["k"] == count]
            print(method, count, np.round(errors, 5))
        for budget in BUDGETS:
            eligible = [r["k"] for r in rows if r["scenario"] == scenario
                        and r["method"] != "per_horizon" and r["horizon_us"] == "joint"
                        and r["p95_nm"] <= budget]
            print(f"Tolerance {budget} nm, best observed joint k:", min(eligible, default="-"))
    return rows


def plot(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (left, right) = plt.subplots(1, 2, figsize=(11.8, 4.6), layout="constrained")
    methods = [("tuned", 1), ("shared", 2), ("modes", 3)]

    def values(scenario, field):
        joint = {(row["method"], row["k"]): row[field] for row in rows
                 if row["scenario"] == scenario and row["horizon_us"] == "joint"}
        return np.array([joint[method] for method in methods])

    for ax in (left, right):
        ax.set_yscale("log")
        ax.set_xticks([1, 2, 3])
        ax.set_xlim(0.8, 3.2)
        ax.set_xlabel("Число температурных координат")
        ax.set_ylabel("95-й процентиль ошибки, нм")
        ax.grid(axis="y", alpha=0.22)
        ax.spines[["right", "top"]].set_visible(False)
        ax.set_ylim(0.0001, 5000)
    left.set_title("А   Форма профиля и шум", weight="bold", loc="left")
    right.set_title("Б   Перенос с 1 мс на 0,1 мс", weight="bold", loc="left")
    for ax, scenario, label, color, marker in [
        (left, "test", "Три моды", "#105a79", "o"),
        (left, "extra_modes", "Шесть мод", "#147964", "s"),
        (left, "noise", "Три моды с шумом", "#b74419", "^"),
        (right, "fast_frozen", "Исходная модель", "#b74419", "^"),
        (right, "fast_calibrated", "Повторная калибровка", "#105a79", "o"),
    ]:
        points = values(scenario, "p95_nm")
        low, high = values(scenario, "ci_low_nm"), values(scenario, "ci_high_nm")
        ax.errorbar([1, 2, 3], points, yerr=[points - low, high - points], label=label,
                    color=color, marker=marker, lw=1.8, capsize=3, markersize=6)
    left.legend(frameon=False, loc="upper left", fontsize=9)
    right.legend(frameon=False, loc="lower left", fontsize=9)
    fig.savefig(HERE / "thermal_dimension.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true")
    options = parser.parse_args()
    results = run()
    if options.plot:
        plot(results)

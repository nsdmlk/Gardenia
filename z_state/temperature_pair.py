"""Matched thermal profiles in a one-way absorption sensitivity test.

Run with python3 -B z_state/temperature_pair.py [--plot] from the repository root.
Time in microseconds, full width in metres, currents relative to the cold steady J.
"""
import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from startup import FAST, SLOW, OFF, deficit, probe

ON = probe.model("A0")
WIDTH = 0.1247
BEAM = ON.diagnostics(WIDTH)["d_m"]
MODES = np.array([1, 3, 5])
# Coefficients of cos(n*pi*x/2), x = 2(r-r_s)/W0. Both peaks and means match.
PROFILES = {
    "flat": np.zeros(3),
    "A": 0.05 * np.array([1.02, 0.03, -0.05]),
    "B": 0.05 * np.array([0.98, -0.03, 0.05]),
}
TIMES = np.array([100., 1000., 5000.])
SOURCE_SCALE = 1 / (1 / SLOW - 1 / FAST)


@dataclass(frozen=True)
class Settings:
    sensitivity: float = 8.
    depth: float = 1.
    relaxation: float = 1000.
    beam_factor: float = 1.
    initial_current: float = 0.


def modes(x):
    return np.cos(np.outer(x, MODES) * np.pi / 2)


def beam_quadrature(settings, points):
    x, weights = np.polynomial.legendre.leggauss(points)
    beam = np.exp(-(x * WIDTH / (2 * BEAM * settings.beam_factor))**2)
    weights *= beam
    weights /= weights.sum()
    return weights, modes(x)


def absorption(profile, settings, points):
    # Parallel independent beamlets with equal cold optical depth.
    weights, basis = beam_quadrature(settings, points)
    basis *= profile
    cold = -np.expm1(-settings.depth)

    def fraction(t):
        theta = basis @ np.exp(-MODES**2 * t / settings.relaxation)
        optical_depth = settings.depth * np.exp(settings.sensitivity * theta)
        return weights @ (-np.expm1(-optical_depth))

    return fraction, cold


def trajectory(profile, settings, power, times, *, refined=False):
    """Evolve an on/off branch. Integrate displacement to resolve small gaps."""
    fraction, cold = absorption(profile, settings, 128 if refined else 64)
    initial_source = SOURCE_SCALE * settings.initial_current
    initial = [-initial_source / FAST, initial_source / SLOW, 0.]

    def rhs(t, state):
        fast, slow, displacement = state
        width = WIDTH + displacement
        source = power * SOURCE_SCALE * fraction(t) / cold
        off_rate = OFF(0, width)
        cd_rate = ON(0, width) - off_rate
        speed = (off_rate + (fast + slow) * cd_rate) / (probe.TAU * 1e6)
        return [-source - FAST * fast, source - SLOW * slow, speed]

    result = solve_ivp(rhs, (0, times[-1]), initial, t_eval=times,
                       method="Radau" if refined else "DOP853",
                       max_step=2 / FAST, rtol=1e-11 if refined else 1e-9,
                       atol=[1e-13, 1e-13, 1e-18] if refined else [1e-11, 1e-11, 1e-16])
    if not result.success:
        raise RuntimeError(result.message)
    return result.y[2], result.y[0] + result.y[1]


def compare(settings, times=TIMES, *, refined=False):
    # With zero power, temperature drops out of the equations exactly.
    off, _ = trajectory(PROFILES["flat"], settings, 0, times, refined=refined)
    gains = {}
    for name, profile in PROFILES.items():
        on, current = trajectory(profile, settings, 1, times, refined=refined)
        gains[name] = (off - on) * 1e6  # micrometres
        if name == "flat":
            analytic = [1 - (1 - settings.initial_current) * deficit(t) for t in times]
            np.testing.assert_allclose(current, analytic, atol=1e-8, rtol=0)
    return gains


def matched_absorption(settings):
    """Rescale B to match initial absorption, then compare again at later times."""
    left, right = PROFILES["A"], PROFILES["B"]
    target = absorption(left, settings, 128)[0](0)

    def mismatch(scale):
        return absorption(scale * right, settings, 128)[0](0) - target

    factor = brentq(mismatch, 1, 1.5)
    assert abs(mismatch(factor)) < 1e-12
    gaps = []
    for refined in (False, True):
        a, _ = trajectory(left, settings, 1, TIMES, refined=refined)
        b, _ = trajectory(factor * right, settings, 1, TIMES, refined=refined)
        gaps.append((b - a) * 1e6)
    np.testing.assert_allclose(gaps[0], gaps[1], atol=1e-7, rtol=0)
    assert gaps[0][0] > 0 and gaps[0][1] < 0
    print(f"Same initial absorption: B scale={factor:.10f}, A - scaled B [um]={gaps[0]}")


def matched_beam_temperature(settings):
    """Find profiles invisible to two linear measurements at the initial time."""
    weights, basis = beam_quadrature(settings, 128)
    mean = weights @ basis
    slope = -mean * MODES**2 / settings.relaxation
    for label, second in (("peak", np.ones_like(mean)), ("slope", slope)):
        direction = np.cross(mean, second)
        perturbation = 0.002 * direction / np.max(np.abs(direction))
        centre = np.array([0.05, 0., 0.])
        left, right = centre + perturbation, centre - perturbation
        for row in (mean, second):
            np.testing.assert_allclose(left @ row, right @ row, atol=1e-14, rtol=0)
        for profile in (left, right):
            shape = modes(np.linspace(0, 1, 1001)) @ profile
            assert np.all(np.diff(shape) <= 0) and abs(shape[-1]) < 1e-14

        def gap(config, refined):
            a, _ = trajectory(left, config, 1, TIMES, refined=refined)
            b, _ = trajectory(right, config, 1, TIMES, refined=refined)
            return (b - a) * 1e9  # off trajectories coincide, result in nm

        nominal = gap(settings, False)
        np.testing.assert_allclose(nominal, gap(settings, True), atol=1e-5, rtol=0)
        np.testing.assert_allclose(gap(Settings(sensitivity=0), False), 0, atol=1e-9)
        assert abs(nominal[1]) > 1e-5
        print(f"Matched beam mean {left @ mean:.10f} and {label}: A - B [nm]={nominal}")


def checks():
    left, right = PROFILES["A"], PROFILES["B"]
    mean_weights = 2 * np.sin(MODES * np.pi / 2) / (np.pi * MODES)
    np.testing.assert_allclose([left.sum(), right.sum()], 0.05)
    np.testing.assert_allclose(left @ mean_weights, right @ mean_weights)
    for profile in (left, right):
        shape = modes(np.linspace(0, 1, 1001)) @ profile
        assert np.all(np.diff(shape) <= 0) and abs(shape[-1]) < 1e-14

    default = Settings()
    gains = compare(default)
    refined = compare(default, refined=True)
    for name, profile in PROFILES.items():
        fraction, cold = absorption(profile, default, 128)
        print(f"{name}: mean={profile @ mean_weights:.8f}, absorbed(0)={fraction(0):.8f}, "
              f"S(0)/S_cold={fraction(0)/cold:.8f}, gain [um]={gains[name]}")
    error = max(np.max(abs(refined[name] - gains[name])) for name in gains)
    assert error < 1e-7
    print("Horizons [us]:", TIMES)
    print("Max |DOP853/64 - Radau/128| [um]:", error)
    print("A - B [um]:", gains["A"] - gains["B"])
    print("A - B relative to cold gain [%]:", 100 * (gains["A"] - gains["B"]) / gains["flat"])
    assert np.all(gains["A"] > gains["B"]) and np.all(gains["B"] > gains["flat"])
    off_a, _ = trajectory(left, default, 0, TIMES)
    off_b, _ = trajectory(right, default, 0, TIMES)
    np.testing.assert_array_equal(off_a, off_b)
    matched_absorption(default)
    matched_beam_temperature(default)

    cases = {
        "no T dependence": Settings(sensitivity=0),
        "weaker sensitivity": Settings(sensitivity=4),
        "stronger sensitivity": Settings(sensitivity=10),
        "weak absorption": Settings(depth=0.1),
        "near saturation": Settings(depth=5),
        "fast diffusion": Settings(relaxation=100),
        "slow diffusion": Settings(relaxation=10000),
        "broader beam": Settings(beam_factor=2),
        "common pre-current": Settings(initial_current=0.5),
    }
    for name, settings in cases.items():
        result = compare(settings)
        gap = result["A"] - result["B"]
        print(f"{name}: A - B [um] at 1 ms = {gap[1]:.9f}")
        if settings.sensitivity == 0:
            np.testing.assert_allclose(result["A"], result["flat"], atol=1e-12, rtol=0)
            np.testing.assert_allclose(gap, 0, atol=1e-12, rtol=0)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    settings = Settings()
    x = np.linspace(-1, 1, 501)
    times = np.linspace(0, TIMES[-1], 251)
    gains = compare(settings, times)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.1), layout="constrained")
    left, right = axes
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=0.2)
    for name, color in [("A", "#b7461a"), ("B", "#175879")]:
        left.plot(x, 100 * (modes(x) @ PROFILES[name]), lw=2.2, color=color,
                  label=f"Профиль {name}")
    left.axvspan(-BEAM / WIDTH * 2, BEAM / WIDTH * 2, color="#175879",
                 alpha=0.08, label=r"Зона $|r-r_s|\leq d$")
    left.set(xlabel="Радиальная координата x", ylabel="Превышение температуры, %",
             xlim=(-1, 1), ylim=(0, 5.4))
    left.legend(frameon=False, fontsize=9, loc="lower center")
    left.set_title("А   Одинаковые пик и среднее", loc="left", weight="bold", pad=12)
    gap = (gains["A"] - gains["B"]) * 1000
    right.plot(times / 1000, gap, lw=2.3, color="#175879", label="С учётом температуры")
    right.axhline(0, ls="--", color="#697682", label="Поглощение фиксировано")
    right.scatter([1], [gap[50]], color="#b7461a", zorder=3)
    right.annotate(f"{gap[50]:.1f} нм", (1, gap[50]), xytext=(10, -15),
                   textcoords="offset points", color="#b7461a")
    right.set(xlabel="Время после включения, мс", ylabel="Разность сжатия A − B, нм",
              xlim=(0, 5), ylim=(-2, 44))
    right.set_title("Б   Отклик в модели Gardenia", loc="left", weight="bold", pad=12)
    right.legend(frameon=False, fontsize=9, loc="lower right", bbox_to_anchor=(1, 0.12))
    fig.savefig(Path(__file__).with_name("temperature_pair.png"), dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plot", action="store_true")
    options = parser.parse_args()
    checks()
    if options.plot:
        plot()

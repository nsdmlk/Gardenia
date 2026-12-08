"""Numerical acceptance checks T01–T13 and the callable-model contract."""

from dataclasses import replace
import math

import numpy as np
import pytest

from gardenia import SolverSettings, solve
from gardenia.metrics import pair_metrics
from gardenia.physics.synthetic import ConstantDecay, ConstantState, ExponentialDecay, LinearGrowth


@pytest.fixture
def settings():
    return SolverSettings(w0_m=0.09, w_stop_m=0.01, s_end=20)


@pytest.mark.parametrize("k,expected", [(0.01, 8), (0.02, 4)])
def test_linear_event_t01_t02_t06(settings, k, expected):
    result = solve(ConstantDecay(k), settings)
    assert result.status == "event_reached"
    assert result.stop_s == pytest.approx(expected, abs=1e-6)
    assert result.s[-1] == result.stop_s
    assert result.w_m[-1] == pytest.approx(settings.w_stop_m, abs=1e-8)
    assert np.all(np.diff(result.s) > 0)
    assert np.all(result.s <= result.stop_s)
    np.testing.assert_allclose(result.w_m, settings.w0_m - k * result.s, atol=1e-10)
    assert result.nfev > 0


def test_linear_ratio_t03(settings):
    metrics = pair_metrics(solve(ConstantDecay(.01), settings), solve(ConstantDecay(.02), settings), 2)
    assert metrics["ratio_A_over_B"] == pytest.approx(2, abs=1e-6)
    assert metrics["relative_error"] < 1e-6
    assert metrics["ratio_unavailable_reason"] is None


def test_exponential_event_and_trajectory_t04_t05(settings):
    settings = replace(settings, w0_m=.1)
    result = solve(ExponentialDecay(.5), settings)
    expected = 2 * math.log(10)
    assert result.status == "event_reached"
    assert abs(result.stop_s / expected - 1) <= 1e-6
    assert np.max(np.abs(result.w_m - .1 * np.exp(-.5 * result.s))) <= 1e-7


@pytest.mark.parametrize("model,horizon", [(ConstantState(), 20), (LinearGrowth(.01), 20), (ConstantDecay(.01), 1)])
def test_unreached_event_t07(settings, model, horizon):
    result = solve(model, replace(settings, s_end=horizon))
    assert result.status == "horizon_reached"
    assert result.stop_s is None
    assert result.s[-1] == horizon
    assert np.all(np.isfinite(result.w_m))


def test_missing_pair_event_t08(settings):
    metrics = pair_metrics(solve(ConstantDecay(.01), settings), solve(ConstantState(), settings), 2)
    assert metrics["ratio_A_over_B"] is None
    assert metrics["relative_error"] is None
    assert "horizon_reached" in metrics["ratio_unavailable_reason"]


@pytest.mark.parametrize("field", ["w0_m", "w_stop_m", "s_end", "rtol", "atol_m", "max_step_norm"])
@pytest.mark.parametrize("invalid", [0, -1, float("nan"), float("inf"), "0.1", True, None])
def test_invalid_real_settings_t09(settings, field, invalid):
    with pytest.raises(ValueError, match=field):
        replace(settings, **{field: invalid})


@pytest.mark.parametrize("value", [0, 1, 2.5, True, "201", None, float("inf")])
def test_invalid_output_points_t09(settings, value):
    with pytest.raises(ValueError, match="output_points"):
        replace(settings, output_points=value)


@pytest.mark.parametrize("initial", [.01, .001])
def test_initial_at_or_below_threshold_t09(settings, initial):
    with pytest.raises(ValueError, match="w0_m"):
        replace(settings, w0_m=initial)


@pytest.mark.parametrize("model_class", [ConstantDecay, ExponentialDecay, LinearGrowth])
@pytest.mark.parametrize("invalid", [0, -1, float("nan"), float("inf"), "1", True])
def test_invalid_model_parameters(model_class, invalid):
    with pytest.raises(ValueError, match="k"):
        model_class(invalid)


@pytest.mark.parametrize("value", [float("nan"), float("inf"), complex(1, 2), [0.0], True])
def test_nonfinite_or_nonscalar_derivative_t10(settings, value):
    result = solve(lambda s, w: value, settings)
    assert result.status == "solver_failed"
    assert result.stop_s is None
    assert "model derivative" in result.message
    assert result.nfev == 1
    np.testing.assert_array_equal(result.s, [0.0])


def test_model_exception_after_progress_t10(settings):
    calls = 0

    def broken_model(s, w):
        nonlocal calls
        calls += 1
        if s > .5:
            raise RuntimeError("model unavailable")
        return -.01

    result = solve(broken_model, settings)
    assert result.status == "solver_failed"
    assert result.stop_s is None
    assert "RuntimeError: model unavailable" in result.message
    assert result.nfev == calls
    # SciPy does not expose accepted points when the callback raises.
    np.testing.assert_array_equal(result.s, [0.0])
    np.testing.assert_array_equal(result.w_m, [settings.w0_m])


def test_solver_step_failure_keeps_only_available_interval():
    result = solve(lambda s, w: w * w, SolverSettings(w0_m=1, w_stop_m=.5, s_end=2))
    assert result.status == "solver_failed"
    assert result.stop_s is None
    assert 0 < result.s[-1] < 2
    assert np.all(np.isfinite(result.w_m))
    assert "step" in result.message.lower()


def test_exponential_step_convergence_t11(settings):
    settings = replace(settings, w0_m=.1)
    base = solve(ExponentialDecay(.5), settings)
    fine = solve(ExponentialDecay(.5), replace(settings, max_step_norm=.05))
    assert abs(base.stop_s - fine.stop_s) / abs(fine.stop_s) <= 1e-6


def test_output_grid_independence_t12(settings):
    coarse = solve(ExponentialDecay(.5), replace(settings, w0_m=.1, output_points=21))
    fine = solve(ExponentialDecay(.5), replace(settings, w0_m=.1, output_points=201))
    assert len(coarse.s) == 21
    assert len(fine.s) == 201
    assert abs(coarse.stop_s - fine.stop_s) <= 1e-9
    assert coarse.nfev == fine.nfev


def test_reproducibility_t13(settings):
    first = solve(ExponentialDecay(.5), settings)
    second = solve(ExponentialDecay(.5), settings)
    assert first.status == second.status
    assert first.stop_s == pytest.approx(second.stop_s, rel=1e-12, abs=1e-12)
    assert first.nfev == second.nfev
    np.testing.assert_allclose(first.w_m, second.w_m, rtol=1e-12, atol=1e-12)


def test_time_dependent_user_model_and_event_between_grid_points(settings):
    # w(s) = w0 - .01*(s + s**2/2), whose threshold time is sqrt(17)-1.
    result = solve(lambda s, w: -.01 * (1 + s), replace(settings, output_points=2))
    assert result.status == "event_reached"
    assert result.stop_s == pytest.approx(math.sqrt(17) - 1, abs=1e-8)
    assert len(result.s) == 2


def test_rtol_floor_is_recorded(settings):
    result = solve(ConstantDecay(.01), replace(settings, rtol=1e-30))
    assert result.settings.rtol == 100 * np.finfo(float).eps
    assert result.stop_s == pytest.approx(8, abs=1e-6)

"""Arithmetic checks for the analytic reduction in PROOF_RU.md (mm, ms, pp)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "13-rho"))
import rho_certificate as rc  # noqa: E402

m = rc.model
A, pi = m.arb, m.PI
X, T, r = rc.X, rc.T, rc.R
W = rc.W_MIN.union(rc.W_MAX)
F0 = rc.F
LOW, HIGH = A(".03562"), A(".036")
K = pi / 2
V = X * (T - X) / 2
duration = A(".01")
gain = A("1.01")


def check_localization():
    rc.check_model()
    curves = m.curvature()
    rc.cold_cap(curves[1])
    bands = rc.build_bands(curves)
    for rho in (LOW, HIGH):
        a, b, coeff = rc.profile(rho)
        assert a > A(".17") and b > A(".69")
        assert (K * b).sin() > A(".87")
        if rho is LOW:
            bound = min(band.evaluate(rho, coeff) for band in bands)
            assert bound > rc.TARGET
            m.show("left endpoint: global hot lower", bound)
        else:
            assert [band.label for band in bands[:4]] == [
                "d <= 28.25",
                "d <= 29.78",
                "outside 29.81",
                "outside 29.94",
            ]
            bound = min(band.evaluate(rho, coeff) for band in bands[:4])
            assert bound > rc.TARGET
            m.show("right endpoint: hot lower outside corner", bound)
            upper = rc.Counterexample().evaluate(rho, coeff)
            assert upper < rc.TARGET
            m.show("right endpoint: admissible witness upper", upper)


def spatial_bounds():
    # B below includes 100 F0, but not the gain.
    maxima = [A(0)] * 3
    for i in range(286, 300):
        d = A(i).union(A(i + 1)) / 10
        for j in range(32, 50):
            b = A(j).union(A(j + 1)) / 10
            dd, db, bb, gd, gb = m.hessian(d, b, W)
            assert A(".030") < dd < A(".047")
            assert A(".010") < db < A(".023")
            assert A("-.047") < bb < A("-.036")
            assert A("-.67") < gd < A("-.54")
            assert A("-.23") < gb < A("-.12")
            for sign in (-1, 1):
                t = (W / 2 + sign * b) / d
                weight = 100 * F0 * (-t * t).exp() / m.ROOT
                assert 0 < t < A(".47")
                third = [
                    -6 * t + 14 * t**3 - 4 * t**5,
                    2 - 10 * t * t + 4 * t**4,
                    6 * t - 4 * t**3,
                    4 * t * t - 2,
                ]
                for term in third:
                    assert abs(weight * term / d**3) < A(".004")
            # K and its derivatives, including the offset multiplier.
            rs = A("1.9") / A(6).sqrt()
            coef = (
                rs**2 / A("1021.7582426484306") * 64 * A("1e-7") * pi * m.ROOT * 110200
            )
            coef *= 1000 * A("1.5") * A("6.2") / (rs * A("5.51"))
            factor = coef * (-((b / d) ** 2)).exp()
            value = factor * (A(".102") / W + A(".07") / d - A(".021") * W / d**2)
            deriv = (
                factor * (-A(".102") / W**2 - A(".021") / d**2),
                factor * (-A(".07") / d**2 + A(".042") * W / d**3)
                + 2 * b * b / d**3 * value,
                -2 * b / d**2 * value,
            )
            for idx, val in enumerate(deriv):
                maxima[idx] = max(maxima[idx], abs(val).upper())
    m.show("max |K_W|, |K_d|, |K_b|", *maxima)
    assert maxima[0] < A(".004") and max(maxima[1:]) < A(".002")


def envelope_bounds():
    d = A("28.6")
    assert A("29.94") - T * m.V > d
    assert 4820 - 48 * 25 > 3200  # integer micrometres
    assert A(".956") + T * m.GAIN < gain
    assert A(".31") < W / (30 * m.ROOT)
    assert W / (d * m.ROOT) < A(".33")
    assert (-(((W / 2 + 5) / d) ** 2)).exp() > A(".8")
    assert (1 - 2 * ((W / 2) ** 2 + 25) / d**2) / 30 > A(".025")
    assert 1 / d < A(".035") and 10 / d**2 < A(".013")
    assert 2 * A("4.82") / 900 * (1 - 2 * (W / 2) ** 2 / d**2) > A(".0088")
    assert A(".082") < m.q(30) / 1000 < m.q(d) / 1000 < A(".087")
    assert A(".632") < F0 and F0 + A(".03") < A(".663")
    assert 100 * A(".663") / (d * m.ROOT) < A("1.32")
    assert A(".33") * A(".663") / F0 < A(".35")
    assert (3 * A(".1") * A(".087") * 3 * duration).exp() < A("1.001")
    assert 4 / pi * (-A("3.6") * (X - duration)).exp() < A(".013")
    assert A("-.0363").exp() > A(".96")
    # Pointwise peak during probes 2 and 3 and their thermal signals.
    heat = A(".1") * A(".087") * duration * A(".663")
    assert heat * A("1.001") < A(".00006")
    assert A(".009") * A(".013") + 2 * heat < A(".00024")
    assert A(".01") * 4 / pi * (-A("3.6") * (T - X - duration)).exp() + heat < A(
        ".00006"
    )
    assert 295 * A(".33") * A(".00024") < A(".024")
    assert 295 * A(".33") * A(".00006") < A(".006")
    assert (A(".009") + 3 * heat) * A("1.001") < A(".01")
    assert 3 * duration * A(".1") * A(".087") * 3 * A(".01") < A(".00001")
    assert (100 * F0 + 295 * A(".01")) / (d * m.ROOT) < A("1.32")
    assert A(".000085") + A(".0000126") * A("48.01") < A(".0007")
    assert 293 * A(".009") * A(".87") * A(".31") * A(".8") * 2 / pi * A(".96") > A(
        ".34"
    )


def feedback_and_order():
    # Vw <= exp(f' t + K_W * int I) * (dw0 + forcing + coupling * Vw).
    amp = (A(".00041") * A("48.01") + A(".004") * A(".00105")).exp()
    per_signal = A(".05") * A(".1") * duration / (100 * F0)
    factor = amp / (1 - amp * 3 * per_signal * A("1.32"))
    assert factor < A("1.03")
    assert 2 * gain * A("1.32") < A("2.67")
    # Fixed-path signal first-response ratio, later probes vs first.
    ratio = A("1.001") * A(".013") * 295 * 30 / (293 * A(".8") * A("28.6"))
    assert ratio < A(".02")
    assert factor * per_signal * A("1.04") < A("1e-6")
    assert (1 - r) * A(".95") - gain * A(".02") - A("2.67e-6") > A(".90")
    # Geometry differences at fixed W and resulting width perturbation.
    signal = 100 * A(".33") * A(".663") * A(".035") + 3 * A(".006") * A(".035")
    assert signal < A(".77")
    assert factor * (A(".002") * A(".00105") + per_signal * 3 * signal) < A("1e-5")
    # One power change, derivative per unit power.
    assert A(".087") * duration * A(".663") * A("1.001") * 295 * A(".33") < A(".057")
    assert factor * (A(".05") * duration * A(".35") + per_signal * 3 * A(".057")) < A(
        ".00019"
    )
    assert 293 * A(".082") * A(".8") * A(".632") * duration / 2 * A(".31") * A(
        ".8"
    ) * 2 / pi * A(".96") > A(".009")
    assert (1 - r) * A(".95") * A(".009") - gain * A(".02") * A(".057") - A("2.67") * A(
        ".00019"
    ) > 0
    assert A(".009") > A("1.32") * A(".00019")


def intercepts():
    # Straight path to clipped slopes with first geometry and gain at the corner.
    gradient = V * (
        gain * 4 * A(".025") ** 2 * A(".008")
        + 2 * A(".001") * A(".025") * 2 * A(".047")
    )
    assert gradient < A(".00076")
    assert V * 4 * A(".025") ** 2 * A(".047") < A(".0036")
    # h>0 or j>0 is reduced to zero. Bound the absolute derivative along the clipping segment.
    clip_d = X * (gain * A("1.2") * (A(".047") + A(".023")) + A(".048") * A(".67")) / T
    clip_b = (
        X
        * (gain * (A("1.2") * A(".023") + A(".18") * A(".047")) + A(".048") * A(".23"))
        / T
    )
    clip_a = X * A("1.2") * (A(".67") + A(".23")) / T
    # Changes of the last two thermal signals, including sources from earlier pulses.
    later = gain * (A(".024") + 2 * A(".006") + r * (A(".006") + 3 * A(".006")))
    later += 2 * gain * A("1.32") * A(".0007")
    margin_d = (
        (1 - r) * A(".95") * A(".34") * A(".025")
        - gradient
        - clip_d
        - later * A(".035")
        - A(".0000267")
    )
    margin_b = (
        (1 - r) * A(".95") * A(".34") * A(".0088")
        - gradient
        - clip_b
        - later * A(".013")
        - A(".0000267")
    )
    margin_a = (
        (1 - r) * A(".34")
        - A(".0036")
        - clip_a
        - A(".024")
        - r * A(".006")
        - 2 * A("1.32") * A(".0007")
    )
    m.show("intercept penalties d,b,a", margin_d, margin_b, margin_a)
    assert min(margin_d.lower(), margin_b.lower(), margin_a.lower()) > 0


def slopes():
    # H=-d', J=-b', l=a'. Background at the corner relative to (0,v,0).
    h2 = V * A(".95") * A(".030")
    hj = V * A(".95") * 2 * A(".010")
    j2 = V * A(".95") * A(".036")
    gain_j = X * (T - X) * A(".12")
    later = gain * (
        A(".024") * X + A(".006") * X + r * (A(".006") * T + A(".006") * (X + T))
    )
    later += 2 * gain * X * A("1.32") * A(".0007")
    cost_h = later * A(".035") + A(".0000267") * T
    cost_j = later * A(".013") + A(".0000267") * T
    cost_gain = X * (A(".024") + A(".006") + 2 * A("1.32") * A(".0007"))
    m.show("slope costs H,v-J,l", cost_h, cost_j, cost_gain)
    assert j2 * m.V > cost_j
    assert hj * m.V / 2 > cost_h and gain_j * m.V / 2 > cost_gain
    assert (j2 * m.V - cost_j) * m.V / 2 > cost_gain * m.GAIN + cost_h**2 / (4 * h2)


def initial_width():
    # Width difference relative to its initial value.
    error = A("1.03") * (
        A(".004") * A(".00105")
        + 3 * A(".05") * A(".1") * duration * A("1.32") / (100 * F0)
    )
    assert error < A(".00001")
    assert A("1.03") * A(".00041") * A("48.01") + error < A(".021")
    bg = 100 * F0 / (30 * m.ROOT)
    drift = bg * 2 * (A("1.03") * A(".00041") * (X + duration) + error)
    defect = bg * A(".013") * 2 * m.V * X
    # Five propagation intervals. Each difference due to the domain
    # in a single interval decays during all subsequent intervals.
    total = A(".00001")
    for i in range(5):
        peak = A(".009") * (-A("3.6") * X * i / 5).exp() + A(".00006")
        decay = min(A(1), 4 / pi * (-A("3.6") * X * (4 - i) / 5).exp())
        total += (peak + (A(".00006") if i in (0, 4) else A(0))) * decay
    later = 295 * total * A("1.03") / (30 * m.ROOT)
    # Heat lost from the first pulse through the fixed inner layer.
    loss = K * (1 - rc.W_MIN / rc.W_MAX + 8 / (3 * m.ROOT * rc.W_MIN))
    first = (1 - r) * 293 * A(".009") * A(".8") / (30 * m.ROOT) * (2 / pi - HIGH - loss)
    m.show(
        "initial W: positive, drift, background, second", first, drift, defect, later
    )
    assert first > drift + defect + later


def main():
    check_localization()
    spatial_bounds()
    envelope_bounds()
    feedback_and_order()
    intercepts()
    slopes()
    initial_width()
    print("PASS")


if __name__ == "__main__":
    main()

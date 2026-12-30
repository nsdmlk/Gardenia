"""Interval enclosure of the shape radius for the fixed Gardenia decision rule."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "audit-02-12"))
import certificate as model  # noqa: E402

A, PI, ROOT = model.arb, model.PI, model.ROOT
X, T = A("1.298"), A(48)
R = X / T
W_MIN, W_PAIR, W_MAX = A("16.50990"), A("16.51006"), model.Z
HOT, COLD = model.HOT, model.COLD
P, P_MAX = model.P_MIN, model.P_MAX
F, L = model.F, model.L
GAIN_MIN, GAIN_MAX = model.A_MIN, model.A_MAX
SLOPE = 800 / A(1).exp()
DERIV_MIN = A("293.3")
K = PI / 2
THRESHOLD, NOISE = A(".23021"), A(".1")
TARGET = THRESHOLD + 2 * NOISE
N = 161
ETA = A("1e-5")


def tangent(rho, left):
    """Bracket contact by exact dyadic bisection on a monotone branch."""
    lo, hi = (A(0), A(".375")) if left else (A(".5"), A(1))

    def residual(u):
        value = (K * u).cos() - rho + K * (u if left else u - 1) * (K * u).sin()
        return value - 1 if left else -value

    assert residual(lo) < 0 < residual(hi)
    for _ in range(80):
        mid = (lo + hi) / 2
        value = residual(mid)
        if value < 0:
            lo = mid
        elif value > 0:
            hi = mid
        else:
            raise ArithmeticError("Increase interval precision")
    return lo.union(hi)


def profile(rho):
    """Cosine coefficients of the pointwise least profile in the closed class."""
    a, b = tangent(rho, True), tangent(rho, False)
    assert 0 < a < b < 1

    def primitive(n, u):
        return u if n == 0 else (n * K * u).sin() / (n * K)

    def coefficient(n):
        integral = sum(primitive(j, b) - primitive(j, a) for j in (n - 1, n + 1)) / 2
        return 2 * (K * (K * a).sin() + K * K * integral) / (n * K) ** 2

    return a, b, [coefficient(n) for n in range(1, N + 1, 2)]


class FreeResponse:
    """Mean free-temperature response on a comparison slab, without gain or slope."""

    def __init__(self, w, d, b, delay):
        z = model.decay(w) * 1000 * L
        age = model.decay(w) * delay
        end = 5 if delay else N
        self.weights = []
        for n in range(1, end + 1, 2):
            average = -(-z * n * n).expm1() / (z * n * n)
            weight = model.mode(w, d, b, n) * average * (-age * n * n).exp()
            self.weights.append(weight)
        mass = w / (ROOT * d)
        self.tail = (
            2 * mass / (K * K * z) * (-age * (end + 2) ** 2).exp() / (8 * end**4)
        )

    def evaluate(self, coefficients):
        value = sum(weight * c for weight, c in zip(self.weights, coefficients))
        return value + self.tail * A(-1).union(A(1))


def check_model():
    model.dynamics()
    assert model.U + A(".003") - A(".000085") >= W_MIN
    assert A("16.50698517") + A(".003") * A(".02009").exp() < W_PAIR
    assert A(".08") ** 2 / 2 * (1 + A(".08") * A(".08").exp() / 3) < A(".004")
    assert 800 * A(".08").exp() * (-A(".08").exp()).exp() > DERIV_MIN
    assert 2 * P_MAX * model.q(16) * L + HOT * 4 / PI * (-A("3.6") * X).exp() < A(
        ".0005"
    )
    assert 3 * P_MAX * model.q(16) * L + HOT < A(".01")
    # Domination of the negative free-response kernel by the first one.
    gmin = (-(((W_MAX / 2 + 5) / 16) ** 2)).exp()
    first = (1 - R) * GAIN_MIN * DERIV_MIN * (W_MIN / 30) * gmin * A("-.0363").exp()
    second = (
        GAIN_MAX
        * SLOPE
        * (W_MAX / 16)
        * 2
        * (-A("3.6") * X).exp()
        / (1 - (-8 * A("3.6") * X).exp())
    )
    assert first > second
    model.show("kernel coefficients lower/upper (common factor removed)", first, second)
    # Upper bound on the fraction of kernel mass available in a single pulse.
    fast, slow = A(88400), A(15200)
    kernel_mass = 1 - (fast * (-slow * L).exp() - slow * (-fast * L).exp()) / (
        fast - slow
    )
    assert 0 < kernel_mass < A(".05")


def self_response(w, d, b, power, lower, peak):
    heat = model.self_heat(w, d, b, count=17)
    if lower:
        return DERIV_MIN * power * F * heat.lower()
    return SLOPE * power * (F + 3 * peak) * heat.upper()


def motion(d, lower, small_width=False):
    # Per-pulse contraction cap in micrometres. Times in ms.
    contract = (
        A(".05") * P_MAX * L * model.overlap(W_MAX, d, 0) * (F + A(".03")) / F * 10**6
    )
    drift = A(".00126") if small_width else A(".0126")
    count = A(".05") + 2 * R if lower else A("1.05")
    return (
        100
        * F
        * GAIN_MAX
        / (ROOT * d)
        * A(".001")
        * (count * contract + drift * (X + A(".01")))
    )


def cold_cap(curvature):
    thermal = GAIN_MAX * SLOPE * A(".536") * (COLD + P_MAX * model.q(16) * L / 2)
    # First and last pulses have positive weights of total one. The
    # earlier contributions at the last pulse are exponentially small.
    assert A(".0005") * 4 / PI * (-A("3.6") * (T - X - A(".01"))).exp() < COLD
    cap = thermal + curvature * X * (T - X) / 2 + motion(A(16), False)
    assert cap + 2 * NOISE < THRESHOLD
    model.show("cold upper, all shapes", cap)


def corner_floor(d0, b0, a0):
    """Keep the slope constraints when bounding the background curvature.

    Split the width slope. A beam narrowing rapidly cannot have an
    arbitrarily negative mixed term at the same time as the offset falls.
    """
    v = model.V
    floor = A(0)
    cuts = [-v, -A(".009"), -A(".003"), -A(".001"), (30 - d0) / T]
    assert d0 - v * T > A("28.6") and b0 - v * T > A(3)
    for h0, h1 in zip(cuts, cuts[1:]):
        for i in range(286, 300):
            if A(i + 1) / 10 < d0 + h0 * T:
                continue
            for j in range(30, 50):
                if A(j + 1) / 10 < b0 - v * T:
                    continue
                d = A(i).union(A(i + 1)) / 10
                b = A(j).union(A(j + 1)) / 10
                dd, db, bb, gd, gb = model.hessian(d, b, W_MIN.union(W_MAX))
                assert dd > 0 and bb < 0 and db > 0
                # Gain is a1+t*rate. After dropping dd*h² the expression
                # is separately affine in a1, t, h and rate, concave in j.
                for rate in ((GAIN_MIN - a0) / T, model.GAIN):
                    gain = a0 + max(A(0), T * rate)
                    for h in (h0, h1):
                        for j_slope in (-v, (5 - b0) / T):
                            for a in (GAIN_MIN, gain):
                                value = a * (
                                    2 * db * h * j_slope + bb * j_slope**2
                                ) + 2 * rate * (gd * h + gb * j_slope)
                                floor = min(floor, value.lower())
    return floor


def cubic_loss(w, d, b, upper, rho, coefficients):
    # v is the normalized free solution. Delta = decayed cosine - v
    # lies in [0,rho]. Only modes 1 and 3 enter the linear term in Delta.
    z = model.decay(w) * 1000 * L

    def avg(k):
        return -(-k * z).expm1() / (k * z)

    deficit = 3 * (3 * (1 - coefficients[0]) * avg(3) - coefficients[1] * avg(11)) / 8
    assert deficit > 0
    mass = w / (ROOT * d)
    if upper:
        moment = 4 / (3 * PI) * avg(3) - deficit + 3 * rho * rho * 2 / PI
        factor = 1 + A(".08") * A(".08").exp() / 3
        weight = (-((b / d) ** 2)).exp()
    else:
        factor = A(".998")
        weighted_cos_cube = (
            (3 * model.mode(w, d, b) + model.mode(w, d, b, 3)) / 4 * avg(3)
        )
        weight = A(1)
        moment = weighted_cos_cube / mass - (-((b / d) ** 2)).exp() * deficit
    assert moment > 0
    return SLOPE * (A(64) / 6) * factor * HOT**3 * mass * weight * moment


def additional_heat():
    # The lower profile dominates 0.87*cos on the interval under study.
    # The free solution therefore strengthens the first pulse source.
    d = A(30)
    gmin = (-((W_MIN / 2) ** 2 + 25) / d**2).exp()
    strength = P * model.q(d) * gmin * (DERIV_MIN / 100) * HOT * A(".87")
    signal = (
        strength
        * L
        / 2
        * (-model.decay(W_MIN) * 1000 * L).exp()
        * model.mode(W_MIN, d, 5)
    )
    return (1 - R) * GAIN_MIN * DERIV_MIN * signal


class HotBand:
    def __init__(
        self, label, minimum, alternatives, curvature, wlow=W_MIN, whigh=W_MAX
    ):
        self.label = label
        d0, b0, a0 = map(A, minimum)
        d2 = max(A(16), d0 - model.V * X)
        b2 = max(A(0), b0 - model.V * X)
        a2 = min(GAIN_MAX, a0 + model.GAIN * X)
        self.geometry = d0, b0, a0, wlow
        self.first = [
            (A(g), FreeResponse(wlow, A(d), A(b), 0)) for d, b, g in alternatives
        ]
        self.second = FreeResponse(whigh, d2, b2, X)
        self.a2 = a2
        early = self_response(W_MIN, A(30), 5, P, True, 0)
        middle = self_response(W_MAX, d2, b2, P_MAX, False, A(".0005"))
        own = (
            min(
                (gain * early - (gain + model.GAIN * X) * middle).lower()
                for gain in (GAIN_MIN, a0)
            )
            - R * (a0 - GAIN_MIN) * early
        )
        # Propagate a constant initial cap from the end of probe 1.
        # Integrate the leading cosine instead of using its maximum.
        age = model.decay(whigh) * (X - 1000 * L)
        tail = (-9 * age).exp() / (1 - (-16 * age).exp())
        overlap = (
            model.mode(whigh, d2, b2) * (-age).exp()
            + model.overlap(whigh, d2, b2) * tail
        )
        leftover = P_MAX * model.q(d2) * L * (F + A(".03")) * 4 / PI * overlap
        self.offset = (
            additional_heat()
            + own
            - a2 * SLOPE * leftover
            + curvature * X * (T - X) / 2
            - motion(max(A(16), d0 - model.V * T), True)
        )

    def evaluate(self, rho, coefficients):
        d0, b0, a0, wlow = self.geometry
        loss = (1 - R) * a0 * cubic_loss(wlow, d0, b0, True, rho, coefficients)
        first = min(
            (gain * response.evaluate(coefficients)).lower()
            for gain, response in self.first
        )
        second = self.a2 * self.second.evaluate(coefficients).upper()
        return (self.offset - loss + SLOPE * HOT * ((1 - R) * first - second)).lower()


def build_bands(curves):
    low, _, wide, edge = curves
    bands = [
        HotBand("d <= 28.25", (16, 0, "1.05"), [("28.25", 5, ".95")], low),
        HotBand("d <= 29.78", ("28.25", 0, "1.05"), [("29.78", 5, ".95")], wide),
    ]
    minimum = ("29.78", 0, "1.05")
    curvature = edge
    for d, b, g in [
        ("29.81", "4.40", ".956"),
        ("29.94", "4.82", ".9519"),
        ("29.98", "4.94", ".9506"),
        ("29.989", "4.967", ".95034"),
        ("29.993", "4.977", ".95024"),
    ]:
        alternatives = [(d, 5, ".95"), (30, b, ".95"), (30, 5, g)]
        bands.append(HotBand("outside " + d, minimum, alternatives, curvature))
        minimum = (d, b, g)
        curvature = corner_floor(*map(A, minimum))
    # W0 <= 16.512 or larger. During the first two probes a width
    # can lose at most .000085 mm and gain at most .000017 mm.
    assert A(".0126") * (X + A(".01")) < A(".017")
    for lower, upper in [
        (W_MIN, A("16.51202")),
        (A("16.51191"), A("16.51802")),
        (A("16.51791"), W_MAX),
    ]:
        bands.append(
            HotBand(
                "corner " + str(float(lower)),
                minimum,
                [(30, 5, ".95")],
                curvature,
                lower,
                upper,
            )
        )
    return bands


class Counterexample:
    def __init__(self):
        d = A(30)
        self.first = FreeResponse(W_PAIR, d, 5, 0)
        self.second = FreeResponse(W_MIN, d, 5 - model.V * X, X)
        # Exact chord defect of the frozen background at the chosen W0.
        w0 = A("16.50998516").union(A("16.50998517"))

        def background(t):
            return 100 * F * GAIN_MIN * model.overlap(w0, d, 5 - model.V * t)

        defect = (1 - R) * background(0) - background(X) + R * background(T)
        # Linear upper source from the free cosine, uniform upper source
        # from heat generated within the pulse and the smoothed centre.
        peak = P * model.q(d) * L + HOT * K * ETA
        first = self_response(W_PAIR, d, 5, P, False, peak)
        first += SLOPE * P * model.q(d) * 3 * HOT * L / 2 * model.mode(W_PAIR, d, 5)
        second = self_response(W_MIN, d, 5 - model.V * X, P_MAX, True, 0)
        last = self_response(W_PAIR, d, 5 - model.V * T, P, False, A(".01"))
        own = GAIN_MIN * ((1 - R) * first - second + R * last)
        assert GAIN_MAX * SLOPE * A(".01") * 4 / PI * (
            -A("3.6") * (T - X - A(".01"))
        ).exp() < A("1e-60")
        # A positive remainder of the first source is still present at X.
        gmin = (-((W_MIN / 2) ** 2 + 25) / d**2).exp()
        previous = P * model.q(d) * L * F * gmin * (-model.decay(W_MIN) * X).exp()
        residual = previous * model.first(W_MIN, d, 5 - model.V * X)
        self.offset = (
            defect
            + motion(d, False, small_width=True)
            + own
            + A("1e-60")
            - GAIN_MIN * model.LOW * residual
        )
        self.smoothing = (
            (1 - R) * GAIN_MIN * SLOPE * HOT * K * ETA * model.overlap(W_PAIR, d, 5)
        )

    def evaluate(self, rho, coefficients):
        early = SLOPE * HOT * self.first.evaluate(coefficients) - cubic_loss(
            W_PAIR, A(30), A(5), False, rho, coefficients
        )
        middle = model.LOW * HOT * self.second.evaluate(coefficients)
        return (
            self.offset + self.smoothing + GAIN_MIN * ((1 - R) * early - middle)
        ).upper()


def main():
    check_model()
    curves = model.curvature()
    cold_cap(curves[1])
    bands = build_bands(curves)
    pair = Counterexample()
    safe, adverse = A(".03562"), A(".036")
    a, b, coeff = profile(safe)
    assert (K * b).sin() > A(".87")
    model.show("safe rho, tangent contacts", safe, a, b)
    floors = []
    for band in bands:
        floor = band.evaluate(safe, coeff)
        model.show("hot lower | " + band.label, floor)
        floors.append(floor)
    assert min(floors) > TARGET
    model.show("worst certified hot lower after noise", min(floors) - 2 * NOISE)
    a, b, coeff = profile(adverse)
    assert K * ETA < adverse
    model.show("adverse rho, tangent contacts, centre smoothing", adverse, a, b, ETA)
    upper = pair.evaluate(adverse, coeff)
    assert upper < TARGET
    model.show("adverse upper before, after noise", upper, upper - 2 * NOISE)
    model.show("rho interval", safe, adverse)
    print("PASS")


if __name__ == "__main__":
    main()

"""Two-sided enclosure on the single adverse path identified in check_reduction."""

from check_reduction import A, X, T, r, pi, m, rc, F0, duration

D = A(30)
W = A("16.50998516").union(A("16.50998517"))
P = rc.P
Q = m.q(D) / 1000
HOT = rc.HOT
B = [A(5), 5 - m.V * X, 5 - m.V * T]
RATE = m.decay(W)
Z = duration * RATE
S = rc.SLOPE


def box(lo, hi):
    return A(lo).union(A(hi))


def mean_exp(y):
    return -(-y).expm1() / y


def motion():
    # Interval of mean displacement over each pulse. The current has
    # time to fully respond to each earlier pulse, but not the current one.
    f, s = A("88.4"), A("15.2")
    assert f / (f - s) * (-s * (X - duration)).exp() < A("1e-8")
    slab = box("16.50990", "16.51006")
    rs = A("1.9") / A(6).sqrt()
    prefactor = (
        1000 * rs**2 / A("1021.7582426484306") * 64 * A("1e-7") * pi * m.ROOT * 110200
    )
    prefactor *= A("1.5") * A("6.2") / (rs * A("5.51"))
    coupled = prefactor * (A(".102") / slab + A(".07") / D - A(".021") * slab / D**2)
    coupling = coupled * (-((box("3.8", "5") / D) ** 2)).exp()
    free = (slab - m.U.union(A("16.50698517"))) * box(".00035", ".00041")
    relative_peak = [A(".01"), A(".00024"), A(".00006")]
    previous = A(0)
    errors = []
    changes = []
    for t, b, p, peak in zip((A(0), X, T), B, (P, rc.P_MAX, P), relative_peak):
        incoming = p * duration * m.overlap(slab, D, b) * box(1, 1 + 3 * peak / F0)
        integrated = previous * box(".99999999", 1) + incoming * box(
            0, f * s * duration**2 / 24
        )
        speed_weight = (
            sum((-(((slab / 2 + sign * b) / D) ** 2)).exp() for sign in (-1, 1)) / 2
        )
        # Weight growth and contraction separately, since displacement
        # relative to the start may change sign during a probe.
        changes.append(
            100
            * F0
            / (D * m.ROOT)
            * (
                speed_weight * free * (t + duration / 2)
                - speed_weight * coupling * integrated
            )
        )
        # Supremum of path deviations up to the end of this probe.
        distance = max(
            (free * (t + duration)).upper(),
            (coupling * (previous + incoming * f * s * duration**2 / 6)).upper(),
        )
        errors.append(295 * A(".01") / (D * m.ROOT) * distance)
        previous += incoming
    return [delta + err * box(-1, 1) for delta, err in zip(changes, errors)]


def first_loss(rho, coeff):
    # Taylor bounds on 100*(F-F0) around the free temperature.
    mass = W / (D * m.ROOT)
    g = box((-((W / 2) ** 2 + 25) / D**2).exp(), (-A(25) / D**2).exp())
    cube = (3 * m.mode(W, D, 5) + m.mode(W, D, 5, 3)) * mean_exp(3 * Z) / 4
    deficit = (
        3 * (3 * (1 - coeff[0]) * mean_exp(3 * Z) - coeff[1] * mean_exp(11 * Z)) / 8
    )
    assert deficit > 0
    cube -= mass * g * deficit
    cube += mass * g * box(0, 3 * rho**2 * 2 / pi)
    fourth = 3 * mean_exp(4 * Z) / 8
    quartic = mass * g * box(fourth - 4 * rho * 4 / (3 * pi), fourth)
    assert A(".08").exp() / 24 < A(".046")
    assert (A(".5") + A(".08") * A(".08").exp() / 6) ** 2 / 2 < A(".14")
    return (
        S
        * 64
        * HOT**3
        / 6
        * (cube * (1 + 2 * A(".08") ** 2 * box("-.14", ".046")) + 2 * HOT * quartic)
    )


def source_terms():
    # Fixed-slab self-heating contribution in each pulse, plus the
    # first-mode remnant of probe 1 inside probe 2.
    terms = []
    for b, p, peak in zip(B, (P, rc.P_MAX, P), (A(".00006"), A(".00024"), A(".00006"))):
        base = p * m.self_heat(W, D, b, count=45)
        terms.append(base * box(F0, F0 + 3 * peak))
    # The first non-constant source depends on the free profile. Once
    # its inner Gaussian is bounded by constants, use the semigroup law.
    g1 = box((-((W / 2) ** 2 + 25) / D**2).exp(), (-A(25) / D**2).exp())
    slope = box("293.3", S)
    # Use the average of t*exp(-n² lambda t) over a single pulse.
    terms[0] += P * Q * g1 * slope / 100 * HOT * weighted_free()
    terms[0] *= slope
    assert 800 * A(".00192").exp() * (-A(".00192").exp()).exp() > A("294.30")
    terms[1] *= box("294.30", S)
    terms[2] *= box("294.30", S)
    first_mode = 2 * m.mode(W, D, B[0]) * m.mode(W, D, B[1]) / (W / (D * m.ROOT))
    first_mode *= (-RATE * (X - duration)).exp() * mean_exp(Z) ** 2
    tail = W / (D * m.ROOT) * (-9 * RATE * (X - duration)).exp()
    remnant = (
        P * Q * duration * box(F0, F0 + A(".03")) * (first_mode + tail * box(-1, 1))
    )
    terms[1] += box("294.30", S) * remnant
    terms[2] += box(0, "1e-60")
    return terms


def weighted_free():
    # p_rho between cos-rho and cos. The resulting correction is small.
    upper = m.mode(W, D, 5) * (1 - (1 + Z) * (-Z).exp()) / Z**2
    lower = upper - A(".036") * m.overlap(W, D, 5) / 2
    return duration * box(lower, upper)


def enclose(rho, base):
    _, _, coeff = rc.profile(rho)
    first = S * HOT * rc.FreeResponse(W, D, B[0], 0).evaluate(coeff) - first_loss(
        rho, coeff
    )
    second = box("294.30", S) * HOT * rc.FreeResponse(W, D, B[1], X).evaluate(coeff)
    return base + rc.GAIN_MIN * ((1 - r) * first - second) - rc.TARGET


def main():
    rc.check_model()
    corrections = motion()
    sources = source_terms()
    values = [
        100 * F0 * m.overlap(W, D, b) + delta + heat
        for b, delta, heat in zip(B, corrections, sources)
    ]
    base = rc.GAIN_MIN * ((1 - r) * values[0] - values[1] + r * values[2])
    for label, entries in (("motion", corrections), ("source", sources)):
        for i, item in enumerate(entries):
            m.show(f"{label} {i+1}", item.lower(), item.upper())
    left, right = A(".03584"), A(".03590")
    low, high = enclose(left, base), enclose(right, base)
    m.show("left endpoint: D0 minus target", low.lower(), low.upper())
    m.show("right endpoint: D0 minus target", high.lower(), high.upper())
    assert low > 0 and high < 0
    m.show("root bounds", left, right)
    print("PASS")


if __name__ == "__main__":
    main()

"""Independent ball-arithmetic audit of Gardenia 12. See README_RU.md for the proof.

Distances in mm, start times in ms, thermal duration in seconds, output in pp.
Run with python-flint 0.9.0. No code or data from the archive are imported.
"""

from flint import arb, acb, ctx

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ctx.prec = 120
A = arb
PI = A.pi()
ROOT = PI.sqrt()
F = 1 - A(-1).exp()
L = A("1e-5")
CHI = A("0.1")
U, Z, SMALL = A("16.50698516"), A("16.539"), A("16.511")
P_MIN, P_MAX = A(".09025"), A(".09975")
A_MIN, A_MAX = A(".95"), A("1.05")
HOT, COLD = A(".009"), A(".00002")
V, GAIN = A(".025"), A(".001")
LOW, HIGH = A("293.9835"), A("294.3036")


def show(label, *numbers):
    # Display only. All comparisons and subsequent operations use balls.
    print(label, *(f"{float(v):.12f}" for v in numbers))


def q(d):
    return A("4365.363490834583") / (ROOT * d)


def decay(w):
    return 1000 * CHI * PI**2 / w**2  # per ms


def overlap(w, d, b):
    return (((w / 2 + b) / d).erf() + ((w / 2 - b) / d).erf()) / 2


def mode(w, d, b, n=1):
    # Gaussian integral of cos(n*pi*s/w), completed square in the complex plane.
    k = n * PI / w
    h = k * d / 2
    ends = acb((w / 2 - b) / d, -h).erf() + acb((w / 2 + b) / d, h).erf()
    return (acb(-h * h, k * b).exp() * ends).real / 2


def first(w, d, b):
    z = 1000 * L * decay(w)
    return mode(w, d, b) * (-(-z).expm1()) / z


def dynamics():
    assert 10000 * (A(-1).exp() - (-A(".08").exp()).exp()) > LOW
    assert 800 / A(1).exp() < HIGH
    assert HOT + 3 * P_MAX * q(A(16)) * L < A(".01")
    assert COLD + 3 * P_MAX * q(A(16)) * L < A(".0005")
    assert A("3.6") < decay(Z) < decay(U) < A("3.63")
    assert 2 * ((Z / 2) ** 2 + 25) < 16**2
    assert overlap(Z, A(16), 0) < A(".536")
    assert overlap(U, A(30), 5) > A(".294")
    assert 100 * F * A_MAX / (16 * ROOT) < A("2.4")
    rs = A("1.9") / A(6).sqrt()
    time_factor = rs**2 / A("1021.7582426484306")
    poloidal = rs * A("5.51") / (A("1.5") * A("6.2"))
    prefactor = time_factor * 64 * A("1e-7") * PI * ROOT * 110200 / poloidal
    a, b, c = (rs / 100) ** 2, 28 * (rs / 50) ** 2, (A(".015") * rs) ** 2
    drive = (rs / A("6.2")).sqrt() / 2
    slope = 1 / (A("2.44") * A("1.9") ** 2)

    def speed(y):
        return (
            -3 / rs - y * slope + drive * (y / (y * y + a) + y / (y * y + b) - c / y**3)
        )

    assert speed(U / 1000) < 0 < speed(A(".01650698517"))
    y = U.union(Z) / 1000
    derivative = time_factor * (
        -slope
        + drive
        * (
            (a - y * y) / (y * y + a) ** 2
            + (b - y * y) / (y * y + b) ** 2
            + 3 * c / y**4
        )
    )
    assert A(".35") < derivative < A(".41")
    for i in range(160, 300):
        d = A(i).union(A(i + 1)) / 10000
        coeff = prefactor * (A(".102") / y + A(".07") / d - A(".021") * y / d**2)
        assert A(".039") < coeff < A(".05")
    assert 30 * A(".00041") * A(".02009").exp() < A(".0126")
    assert 30 * A(".02132").exp() < 31
    assert A("16.50698517") + A(".031") < Z
    assert A("16.50698517") + A(".003") * A(".02009").exp() < SMALL
    assert 3 * A(".05") * P_MAX * L * A(".536") * (F + A(".03")) / F * 10**6 < A(".085")
    assert (-((A(5) / 16) ** 2)).exp() > A(".90")
    assert A("1.21") * A("-15.2").exp() < A("1e-6")
    assert (
        A(".039") * A("1.805") * A(".90") * A(".294") * A(".002") * A(".999999") * 10**6
        > 37
    )


def hessian(d, b, w):
    # Each endpoint contributes d/dt erf(t) and its second derivative.
    dd = db = bb = gd = gb = A(0)
    for sign in (-1, 1):
        t = (w / 2 + sign * b) / d
        weight = 100 * F * (-t * t).exp() / ROOT
        gd -= weight * t / d
        gb += sign * weight / d
        dd += weight * 2 * t * (1 - t * t) / d**2
        db += sign * weight * (2 * t * t - 1) / d**2
        bb -= weight * 2 * t / d**2
    return dd, db, bb, gd, gb


def curvature():
    # Extremise the time derivative analytically in both velocity variables.
    high, low, wide, very_wide = [A(0)] * 4
    w = U.union(Z)
    intercept, slope, split = A(0), A("0.00000069"), A(".021")
    for i in range(16 * 32, 30 * 32):
        d = A(i).union(A(i + 1)) / 32
        max_age = min(A(48), ((A(i + 1) / 32 - 16) / split).upper())
        for j in range(200):
            b = A(j).union(A(j + 1)) / 40
            dd, db, bb, gd, gb = hessian(d, b, w)
            assert dd > 0 and bb < 0
            for a in (A_MIN, A_MAX):
                for gain_rate in (-GAIN, GAIN):
                    # maximum at h=V (after sign reflection), free j
                    hi = (
                        a * dd * V**2
                        + 2 * gain_rate * gd * V
                        - (a * db * V + gain_rate * gb) ** 2 / (a * bb)
                    )
                    # minimum at j=V, free h
                    lo = (
                        a * bb * V**2
                        + 2 * gain_rate * gb * V
                        - (a * db * V + gain_rate * gd) ** 2 / (a * dd)
                    )
                    slow = (
                        a * dd * split**2
                        + 2 * gain_rate * gd * split
                        - (a * db * split + gain_rate * gb) ** 2 / (a * bb)
                    )
                    intercept = max(
                        intercept,
                        (slow + 48 * slope).upper(),
                        (hi + max_age * slope).upper(),
                    )
                    high = max(high, hi.upper())
                    low = min(low, lo.lower())
                    if i >= 27 * 32:
                        wide = min(wide, lo.lower())
                    if i >= 28 * 32:
                        very_wide = min(very_wide, lo.lower())
    show("background min, max, min d>=27, min d>=28", low, high, wide, very_wide)
    assert low > A("-.000409") and high < A(".000273") and wide > A("-.000093")
    # The interpolation kernel has mean time (x+48)/3, at least 16.4 ms
    # from either end for every x in [1.2,1.6].
    average = (intercept - A("16.4") * slope).upper()
    show("cold curvature intercept, averaged cap", intercept, average)
    assert average < high
    return low, average, wide, very_wide


def witness_curvature(start, rate):
    assert rate < V
    # Check feasibility exactly with integer thousandths in callers.
    w = U.union(SMALL)
    gap, slope = A(1), A(".00000066")
    for i in range(480):
        t = A(i).union(A(i + 1)) / 10
        dd, db, bb, gd, gb = hessian(16 + t * V, start + t * rate, w)
        cold = (A_MAX - t * GAIN) * (
            dd * V**2 + 2 * db * V * rate + bb * rate**2
        ) - 2 * GAIN * (gd * V + gb * rate)
        hot = A_MIN * hessian(A(30), 5 - t * V, w)[2] * V**2
        assert cold - hot > A(".00022")
        gap = min(gap, (cold - hot + slope * i / 10).lower())
    # (x+T)/3 <= 20 for the entire dynamic witness region.
    return (gap - 20 * slope).lower()


def corner_curvature():
    # At t=0 reflect signed offset if necessary. In this corner it stays positive.
    result = A(0)
    for i in range(286, 300):
        for j in range(33, 50):
            dd, db, bb, gd, gb = hessian(
                A(i).union(A(i + 1)) / 10, A(j).union(A(j + 1)) / 10, U.union(Z)
            )
            assert dd > 0 and bb < 0
            # Discard the nonnegative dd term. Minimise the remaining
            # multiaffine terms plus the concave quadratic in the offset speed.
            for a in (A_MIN, A("1.002")):
                for h in (-V, A(".14") / 48):
                    for v in (-V, A(".45") / 48):
                        for gain_rate in (-A(".004") / 48, GAIN):
                            value = a * (
                                2 * db * h * v + bb * v * v
                            ) + 2 * gain_rate * (gd * h + gb * v)
                            result = min(result, value.lower())
    return result


def spectral_factor(z):
    return 2 * (z + (-z).expm1()) / z**2


def self_heat(w, d, b, count=9):
    # Geometry, without power, gain, F or its secant. Monotone in w, d and |b|.
    mass = w / (d * ROOT)
    total = (
        overlap(w, d / A(2).sqrt(), b)
        + (-2 * (b / d) ** 2).exp() * overlap(w, d / A(2).sqrt(), 0)
    ) / (2 * A(2).sqrt())
    z = decay(w) * 1000 * L
    weighted = A(0)
    for n in range(1, 2 * count, 2):
        coeff = 2 * mode(w, d, b, n) ** 2 / mass
        total -= coeff
        weighted += coeff * spectral_factor(z * n * n)
    assert total > 0
    tail = total * spectral_factor(z * (2 * count + 1) ** 2)
    return q(d) * L / 2 * (weighted + tail * A(0).union(A(1)))


def motion(x):
    return A(".0024") * (A(".085") + A(".0126") * (2 * x + A(".02")))


def remnant(w, d, b, peak=1):
    # From one earlier pulse, multiply by exp(-3.6 * start-to-start time).
    return overlap(w, d, b) * P_MAX * q(d) * L * peak * 4 / PI * A(".036").exp()


def joint_heat():
    # Cover 1.2 <= x <= 1.6 jointly. Choosing the extremal weights here
    # keeps the actual optimisation in x independent of the spatial grid.
    r0, r1 = A("1.2") / 48, A("1.6") / 48
    drift = A(".0016")
    cold, hot, wide, edge = [A(0)] * 4
    assert HOT * A("-4.32").exp() + 2 * P_MAX * q(A(16)) * L < A(".0005")
    last_c = A_MAX * HIGH * (F + A(".0015")) * P_MAX * self_heat(Z, A(16), 0).upper()
    last_h = A_MIN * LOW * F * P_MIN * self_heat(U, A(30), 5).lower()
    for i in range(256, 480):
        for j in range(40):
            dl, dh = A(i) / 16, A(i + 1) / 16
            bl, bh = A(j) / 8, A(j + 1) / 8
            dl2, dh2 = max(A(16), dl - A(".04")), min(A(30), dh + A(".04"))
            bl2, bh2 = max(A(0), bl - A(".04")), min(A(5), bh + A(".04"))
            c1 = HIGH * (F + A(".0015")) * P_MAX * self_heat(Z, dl, bl).upper()
            h1 = LOW * F * P_MIN * self_heat(U, dh, bh).lower()
            c2 = LOW * F * P_MIN * self_heat(U, dh2, bh2).lower()
            h2 = HIGH * (F + A(".0015")) * P_MAX * self_heat(Z, dl2, bl2).upper()
            for a in (A_MIN, A_MAX):
                for r in (r0, r1):
                    c = (1 - r) * a * c1 - (a - drift) * c2 + r * last_c
                    h = (1 - r) * a * h1 - (a + drift) * h2 + r * last_h
                    cold = max(cold, c.upper())
                    hot = min(hot, h.lower())
                    if i >= 452:
                        wide = min(wide, h.lower())
                    if i >= 476:
                        edge = min(edge, h.lower())
    show("self heat C upper, H lower all/wide/edge", cold, hot, wide, edge)
    assert cold < A(".00188") and hot > A("-.00233") and wide > A("-.00071")
    return cold, hot, wide, edge


def original(x):
    r, v = x / 48, x * (48 - x) / 2
    c = A(".00188") + A(".00219") + A(".000273") * v + motion(x) + A("1e-7")
    h = min(
        (
            (1 - r) * A(base)
            - A(tail) * (-A("3.6") * x).exp()
            - A(heat)
            - A(k) * v
            - motion(x)
        ).lower()
        for base, tail, heat, k in [
            ("0.46815", ".604", ".00071", ".000093"),
            ("0.49460", "1", ".00233", ".000409"),
        ]
    )
    show("original C,H,threshold,radius", c, h, (h + c) / 2, (h - c) / 4)
    assert c + 2 * A(".1083") < A(".22991") < h - 2 * A(".1083")
    assert (h - c) / 4 > A(".10832")


def build_rule(curves, heats):
    low, high, wide, edge = curves
    cold, hot, hot_wide, hot_edge = heats
    initial = A_MAX * HIGH * COLD * first(Z, A(16), 0)
    assert initial < A(".00219")
    late = A_MAX * HIGH * A(".536") * A(".0005") * 4 / PI * A("-167.004").exp()
    assert late < A("1e-7")  # 3.6*(48-1.6-.01)
    bands = []
    for d1, d2, k, heat in [
        ("28.25", "16", low, hot),
        ("29.75", "28.21", wide, hot_wide),
        ("30", "29.71", edge, hot_edge),
    ]:
        base = A_MIN * LOW * HOT * first(U, A(d1), 5)
        tail = A_MAX * HIGH * (HOT * first(Z, A(d2), 0) + remnant(Z, A(d2), 0))
        assert base > A(".46815") and tail < A(".604" if d2 != "16" else "1")
        if d1 == "28.25":
            assert base > A(".49460")
        if d1 == "30":
            base = (
                LOW
                * HOT
                * min(
                    (A_MIN * first(U, A("29.86"), 5)).lower(),
                    (A_MIN * first(U, A(30), A("4.55"))).lower(),
                    (A(".954") * first(U, A(30), 5)).lower(),
                )
            )
        bands.append((base, tail, k, heat))
        show("band ending at " + d1, base, tail, k, heat)

    d, b = A("29.82"), A("4.51")
    base = A_MIN * LOW * HOT * first(U, A(30), 5)
    tail = A(".9556") * HIGH * (HOT * first(Z, d, b) + remnant(Z, d, b, F + A(".03")))
    corner = corner_curvature()
    show("critical corner", base, tail, corner, hot_edge)
    bands.append((base, tail, corner, hot_edge))

    def rule(x):
        r, v = x / 48, x * (48 - x) / 2
        # Each sign has mass 1 and weighted mean time x. Only one sign
        # can pay for positive growth and the other for total contraction.
        move = A(".0024") * (2 * A(".085") / 3 + A(".0126") * (x + A(".01")))
        c = (1 - r) * initial + cold + late + high * v + move
        h = min(
            (
                (1 - r) * base - tail * (-A("3.6") * x).exp() + k * v + heat - move
            ).lower()
            for base, tail, k, heat in bands
        )
        return c.upper(), h, ((h - c) / 4).lower()

    return rule


def static_pair():
    d = A(30)
    lower = LOW * HOT * first(U, d, 5)
    upper = HIGH * HOT * first(SMALL, d, 5)
    error = HIGH * overlap(SMALL, d, 5) * (COLD + A("2.5") * P_MAX * q(d) * L)
    error += 2 * A("2.4") * (A(".085") + A(".0126") * A("48.01")) / 1000
    show("static first min,max,other error", lower, upper, error)
    assert lower > A(".486") and upper < A(".504") and error < A(".024")
    assert decay(U) / decay(SMALL) - 1 < A(".004")
    assert A(".95") * (A(".506") * A(".75") + A(".048")) / 4 < A(".102")
    assert A(".95") * (A(".506") - A(".486") * A("-1.2705").exp() + A(".048")) / 4 < A(
        ".102"
    )
    assert A(".486") * A(".75") - A(".506") * A("-1.26").exp() - A(".048") > 0


def witness():
    assert 4280 + 48 * 15 == 5000
    k = witness_curvature(A("4.28"), A(".015"))
    h1 = A_MIN * HIGH * HOT * first(SMALL, A(30), 5)
    c1 = A_MAX * LOW * COLD * first(U, A(16), A("4.28"))
    h2 = A_MIN * LOW * HOT * first(U, A(30), 5)
    c2 = (
        A_MAX
        * HIGH
        * (
            COLD * first(SMALL, A(16), A("4.28"))
            + remnant(SMALL, A(16), A("4.28"), F + A(".0015"))
        )
    )
    h3 = (
        A_MIN
        * HIGH
        * (
            HOT * first(SMALL, A(30), A("3.8")) * A("-5.04").exp()
            + remnant(SMALL, A(30), A("3.8")) * (A("-5.04").exp() + A("-3.78").exp())
        )
    )
    hh = A_MIN * (
        P_MIN * HIGH * (F + A(".03")) * self_heat(SMALL, A(30), A("3.8")).upper()
        - P_MAX * LOW * F * self_heat(U, A(30), 5).lower()
    )
    early = self_heat(U, A(16), A("4.28")).lower()
    late = self_heat(U, A("17.2"), 5).lower()
    assert A_MAX * early > A("1.002") * late
    cc = P_MAX * LOW * F * (A(".75") * A_MAX * early + A(".25") * A("1.002") * late)
    cc -= (
        A_MAX
        * P_MIN
        * HIGH
        * (F + A(".0015"))
        * self_heat(SMALL, A(16), A("4.28")).upper()
    )
    show("witness k,H1,C1,H2,C2,H3,Hself,Cself", k, h1, c1, h2, c2, h3, hh, cc)
    assert k > A(".00022") and h1 - c1 < A(".46720") and h2 > A(".46815")
    assert c2 < A(".03567") and h3 < A(".0042") and hh - cc < A(".00106")
    # Independent absolute-value check if the dynamic pair reverses order.
    # Then only the hot second and the cold first/third thermal terms can hurt.
    hot_minus = (
        A_MIN
        * HIGH
        * (
            HOT * first(SMALL, A(30), A("3.8")) * A("-1.26").exp()
            + overlap(SMALL, A(30), A("3.8")) * A("1.5") * P_MAX * q(A(30)) * L
        )
    )
    cold_plus = (
        A_MAX
        * HIGH
        * A(".536")
        * (COLD + A("2.5") * P_MAX * q(A(16)) * L * (F + A(".0015")))
    )
    reverse = (hot_minus + cold_plus + 2 * motion(12) + A(".000682") * 216) / 4
    show("reverse order upper", reverse)
    assert reverse < A(".102")
    # The old exclusion proof already handles T<=19.5 and x>=2.5.
    late_cap = (
        A_MIN
        * HIGH
        * (
            HOT * first(SMALL, A(30), A("3.8")) * A("-70.2").exp()
            + remnant(SMALL, A(30), A("3.8")) * (A("-70.2").exp() + A("-61.2").exp())
        )
    )
    assert late_cap < A("1e-27")
    # Within the surviving box r < .13. Weight the individual pulse
    # contributions before taking the worst admissible ratio.
    assert A("2.5") / A("19.5") < A(".13")
    cc += A(".12") * P_MAX * LOW * F * (A_MAX * early - A("1.002") * late)
    hot_first = self_heat(SMALL, A(30), 5).upper()
    hot_last = self_heat(SMALL, A(30), A("3.8")).upper()
    assert hot_first < hot_last
    hh -= A(".87") * A_MIN * P_MIN * HIGH * (F + A(".03")) * (hot_last - hot_first)
    show("restricted Hself,Cself", hh, cc)
    return h1 - c1, late_cap, h2, c2, hh - cc, k


def envelope(coefficients, refined=False):
    base, late, hot, cold, heat, k = coefficients
    assert base - late > k * 48**2 / 2

    def bound(x, t):
        move = motion(x)
        if refined:
            move = A(".0024") * (2 * A(".085") / 3 + A(".00126") * (x + A(".01")))
        return (
            base
            - (base - late) * x / t
            - hot * (-A("3.63") * x).exp()
            + cold * (-A("3.6") * x).exp()
            + heat
            + 2 * move
            - k * x * (t - x) / 2
        ) / 4

    return bound


def supremum(bound, left="0.35", right="12", time="48"):
    # Direct interval branch and bound. No derivative or sampled maximum needed.
    t = A(time)
    todo = [(A(left), A(right), 0)]
    incumbent = ceiling = A(0)
    while todo:
        lo, hi, depth = todo.pop()
        mid = (lo + hi) / 2
        incumbent = max(incumbent, bound(mid, t).lower())
        cap = bound(lo.union(hi), t).upper()
        if cap < incumbent + A("1e-9"):
            ceiling = max(ceiling, cap)
        else:
            assert depth < 50
            todo.extend([(lo, mid, depth + 1), (mid, hi, depth + 1)])
    return ceiling


def main():
    dynamics()
    curves = curvature()
    heats = joint_heat()
    rule = build_rule(curves, heats)
    original(A("1.4"))
    c14, h14, r14 = rule(A("1.4"))
    show("new at 1.4: C,H,radius", c14, h14, r14)
    assert c14 + 2 * A(".10963") < A(".23066") < h14 - 2 * A(".10963")
    best, tick = max((rule(A(i) / 1000)[2], i) for i in range(1200, 1601))
    c, h, radius = rule(A(tick) / 1000)
    show("selected x,C,H,threshold,radius", A(tick) / 1000, c, h, (c + h) / 2, radius)
    assert tick == 1298
    noise = A(".10970")
    assert c + 2 * noise < A(".23021") < h - 2 * noise
    show("noisy C upper and H lower", c + 2 * noise, h - 2 * noise)
    static_pair()
    old = envelope(
        tuple(map(A, (".46720", ".00420", ".46815", ".03567", ".00106", ".00022")))
    )
    before = supremum(old)
    box = old(A("1.264").union(A("1.265")), A("19.279").union(A("19.281")))
    show("original upper, previous box upper", before, box.upper())
    assert before < A(".11145") and box < A(".10790")
    for lo, hi, t in [
        (".35", "4.875", "19.5"),
        (".35", ".78", "48"),
        ("2.50", "12", "48"),
    ]:
        cap = supremum(old, lo, hi, t)
        show("excluded " + lo + ".." + hi + " at " + t, cap)
        assert cap < A(".1083")
    new = envelope(witness(), refined=True)
    after = supremum(new, right="2.5")
    show("new lower,upper,width", best, after, after - best)
    assert best > A(".109705") and after < A(".110675")
    assert after - best < A(".000970") and after < before
    assert best / after > A(".9912")
    print("PASS")


if __name__ == "__main__":
    main()

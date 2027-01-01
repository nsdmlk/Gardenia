"""Arb verification of the scalar bounds in PROOF_RU.md, with studies 16-18.
No numerical trajectories, mesh data or threshold tables are read.
"""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import sys
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run without -O")
sys.path.insert(
    0, str(Path(__file__).resolve().parents[2] / "paper3" / "18-minimal-state")
)
with redirect_stdout(StringIO()):
    import certificate_dimension as ref

A, pi, F = ref.A, ref.pi, ref.F
w, q, C, k0, k1, eta = ref.b.w0, ref.q, ref.C, ref.k0, ref.k1, ref.eta
p0, p1, L0, L1 = ref.pmin, ref.pmax, ref.L0, ref.L1
amp, d, root = ref.a, ref.d, ref.b.root
alpha = 8 / A(1).exp()
v = A(".43")
H, J = A(".061"), A(".014")
rate = 100 * pi**2 / w**2
N = 16
odd = list(range(1, 2 * N, 2))
ks = [n * pi / 2 for n in odd]
sgn = [(-1) ** i for i in range(N)]


def moments(a):
    # sin(k)/k * sinc(k(1-a)), including the limit at a=1
    return [s / k * (k * (1 - a)).sinc() for k, s in zip(ks, sgn)]


def code(m):
    return m[0] - H * m[1] + J * m[2]


def shape_bounds():
    assert 1 - 3 * H - 5 * J > 0
    z1 = code(moments(A(1)))
    # Enclose D_n(a) by midpoint + Lipschitz remainder (including a=1).
    # |m_n'|<=1/2 by ordering of p_a. Same estimate with ||weight|| for z.
    grid = 2048
    hull = [A(0) for _ in odd]
    edge = moments(A(1))
    for i in range(grid):
        m = moments(A(2 * i + 1) / (2 * grid))
        for j in range(N):
            hull[j] = hull[j].union(m[j] - code(m) * edge[j] / z1)
    spans = []
    for j in range(N):
        radius = (1 + (1 + H + J) * abs(edge[j]) / z1) / (4 * grid)
        spans.append(hull[j].upper() - hull[j].lower() + 2 * radius)
    print("first spans", *spans[:4])
    return spans


def beam_coeffs():
    # G=mean of two shifted Gaussians. Expand exp(-x) through degree 14.
    nmax = 14
    B, D = w / (2 * d), A(5) / d
    x = (B + D) ** 2
    err = 2 * x ** (nmax + 1) / factorial(nmax + 1)
    coeff = [
        sum(
            (-1) ** j
            * A(comb(2 * j, 2 * i))
            * B ** (2 * i)
            * D ** (2 * (j - i))
            / factorial(j)
            for j in range(i, nmax + 1)
        )
        for i in range(nmax + 1)
    ]
    result = []
    for k, s in zip(ks, sgn):
        term = s / k
        total = term * coeff[0]
        for i in range(1, nmax + 1):
            term = s / k - 2 * i * (2 * i - 1) * term / k**2
            total += coeff[i] * term
        result.append(2 * total + (-err).union(err))
    return result


def error_bounds():
    # Bound all effective terminal multipliers relative to k0 F'(0).
    assert q > A(".082") and q < A(".083")
    assert alpha * p1 * q < A(".47")
    assert (-((ref.z / 2) ** 2 + 25) / d**2).exp() > A(".90")
    assert ref.slope > A("2.87")
    assert p0 * q * A(".90") * ref.slope > A(".39")
    assert ref.b.tail < A("1e-18")
    assert amp + A(".76") * p1 * q * L1 < A(".042")
    assert alpha < 3
    assert 8 * A(".76") * p1 * q < A(".971")
    displacement = C * k1 * p1 * L1 * A(".2955") * A(".76") / F
    assert displacement < A(".0039")
    assert A(".003") * (ref.b.growth - 1) < A(".0039")
    assert (
        k0 * (1 - ref.b.tail) * p1 * A(".1342") * A(".294")
        > A(".003") * (ref.b.r * A("3.11")).exp()
    )
    assert A(".375") * ref.tau < A(".11")
    factor = amp * w / (d * root) * alpha * k0
    upper = factor / (F * ref.km * A(".294"))
    lower = factor / (ref.kp * A(".2955") * A(".76"))
    print("conversion lower, upper", lower, upper)
    return upper, lower


def residual(mags, delay, linf, lmax):
    # At y=s/L, bound the free L1 norm by Parseval on the first N modes
    # plus the L2 energy of the initial difference damped at frequency 33.
    grid = 512
    geom = A(".0039") / w * linf
    multiplier = C * k1 / k0
    spread = A(0)
    total = A(0)
    for i in range(grid):
        s = lmax * (i + 1) / grid
        time = delay + rate * L0 * i / grid
        norm = (
            (
                2 * sum((m * (-n * n * time).exp()) ** 2 for n, m in zip(odd, mags))
                + linf**2 * (-2 * (2 * N + 1) ** 2 * time).exp()
            )
            .sqrt()
            .upper()
        )
        free = norm + geom
        spread += free / grid
        # Duhamel with the true propagator acting on (V-v) times
        # the known free solution. Weighted L1 on full physical layer / W0.
        propagated = A(".04") * (A(".47") * s).exp() * lmax * spread
        heat = (v * s).exp()
        x = A(".072") + A(".971") * s
        width = max(
            (multiplier - 1).upper(),
            (1 - (1 - ref.b.tail) * (1 + x - x.exp()).exp()).upper(),
        )
        feedback = multiplier * eta / (1 - eta) * (heat * free + propagated)
        total += (
            heat * (geom + width * free) + multiplier * propagated + feedback
        ) / grid
    return total


def spectral(spans):
    coeff = beam_coeffs()
    assert coeff[0] > 0 and coeff[1] < 0
    print("G coefficients", *coeff[:3])
    assert 400 / w**2 - v / ks[-1] ** 2 > A("1.4")
    tail = 4 / (A("1.4") * L0 * pi**4 * 3 * (N - A(".5")) ** 3)
    print("series tail", tail)
    hi = A(0)
    pairs = [
        (A(".16"), A(".99"), A(".716"), A(".71")),
        (A(0), A(".58"), A(".6755"), A(".325")),
    ]
    witnesses = []
    for a, b, r, linf in pairs:
        assert 0 <= a < b < 1 and 0 < r < 1
        assert max((1 - r).upper(), abs((1 - b) / (1 - a) - r).upper()) < linf
        witnesses.append([m - r * bval for m, bval in zip(moments(a), moments(b))])
    assert amp / (1 - A(".58")) * A(".6755") * 2000 / w < A("1.8")
    assert amp * 2000 / w < A("1.8")
    lo = [[A(1), A(1)] for _ in pairs]
    delays = [A(0), A(".375")]
    for j in range(180):
        left = L0 + (L1 - L0) * j / 180
        r = L0 + (L1 - L0) * (j + 1) / 180

        def mean(n, L):
            u = (rate * n * n - v) * L
            return -(-u).expm1() / u

        B = [b * mean(n, left).union(mean(n, r)) for b, n in zip(coeff, odd)]
        rest = sum(abs(B[i]) * spans[i] for i in range(3, N))
        for i in range(512):
            x = A(i).union(A(i + 1)) / 512
            e = (
                abs(H * B[0] * x + B[1] * x**9) * spans[1]
                + abs(B[2] * x**25 - J * B[0] * x) * spans[2]
                + rest * x**49
            )
            hi = max(hi, e.upper())
        if j < 122:  # L in [.122, .1342] for both witnesses
            for row, match in zip(lo, witnesses):
                for i, t in enumerate(delays):
                    f = sum(
                        c * m * (-t * n * n).exp() for c, m, n in zip(B, match, odd)
                    )
                    row[i] = min(row[i], ((-1 if i == 0 else 1) * f).lower())
    err = residual(spans, A(0), A(1), L1)
    print("uniform spectral upper and residual", hi + tail, err)
    floors = []
    for row, match, pair in zip(lo, witnesses, pairs):
        bounds = []
        for value, t in zip(row, delays):
            err_w = residual(match, t, pair[-1], A(".1342"))
            print(
                "witness a, delay, signed lower incl tail, residual",
                pair[0],
                t,
                value - tail,
                err_w,
            )
            bounds.append((value - tail - err_w).lower())
        floors.append(min(bounds))
    return hi + tail + err, floors


def old_code_check(lower):
    """Reject the old two-atom rule on the gradient class at P=1.919, t=0."""
    a = A(".32")

    def point(z):
        return A(".875") * (1 if z > A(".31") else A(".69") / (1 - z)) + A(".125") * A(
            ".05"
        ) / (1 - z)

    r = point(A(0)) / point(a)
    assert amp * r * 2000 / (w * (1 - a)) < A("1.8")
    match = [i - r * j for i, j in zip(moments(A(0)), moments(a))]
    coeff = beam_coeffs()
    tail = 4 / (A("1.4") * L0 * pi**4 * 3 * (N - A(".5")) ** 3)
    val = A(1)
    for j in range(122):
        left = L0 + A(".0001") * j
        right = left + A(".0001")

        def mean(n, L):
            u = (rate * n * n - v) * L
            return -(-u).expm1() / u

        effect = sum(
            b * m * mean(n, left).union(mean(n, right))
            for n, m, b in zip(odd, match, coeff)
        )
        val = min(val, effect.lower())
    err = residual(match, A(0), A(1), A(".1342"))
    result = lower * (val - tail - err)
    print(
        "two-atom counterexample: peak, spectral lower, error, floor %",
        amp * r,
        val - tail,
        err,
        100 * result,
    )
    assert result > A(".00147")


def main():
    upper, lower = error_bounds()
    hi, floors = spectral(shape_bounds())
    cap = upper * hi
    print("continuous-model upper %", 100 * cap)
    print("reversal lower % (wide, gradient)", *[100 * lower * f for f in floors])
    assert cap < A(".000452")
    assert floors[0] * lower > A(".000247")
    assert floors[1] * lower > A(".000113")
    old_code_check(lower)
    print("PASS")


if __name__ == "__main__":
    main()

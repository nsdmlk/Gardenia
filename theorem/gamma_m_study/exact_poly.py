"""Recover the algebraic value of g_T for a tournament: active paths -> polynomial.

1. LP vertex solution u at t* - delta.
2. For each column, enumerate simple back paths c ~> b whose price is within
   tol of the column minimum; each gives a row (A_p - t B_p) u = 0.
3. Gauss-Newton in mpmath (80 digits) on rows + normalisation.
4. mpmath.findpoly, then sympy factor; keep the factor vanishing at t.
"""
import json
import sys
import mpmath as mp
import numpy as np
import sympy as sp
from gamma_lp import Ring, edges_from_orient, edges_from_bits

mp.mp.dps = 80


def active_rows(m, edges, u, t, tol=1e-6):
    n = 2 * m
    hard = {(i, i + 1) for i in range(0, n, 2)}
    out = {i: [] for i in range(n)}
    for (i, j) in edges:
        out[i].append(j)
    rows = set()
    for b in range(1, n, 2):
        c = (b + 1) % n
        s = list(u)
        s[b] = s[c] = 0.0
        # distances to b (for pruning)
        d = [np.inf] * n
        d[b] = 0
        for _ in range(n):
            for (i, j) in edges:
                w = 0 if (i, j) in hard else s[i] + s[j]
                d[i] = min(d[i], d[j] + w)
        best = d[c]
        if best / (u[b] + u[c]) > t + 1e-5:
            continue
        limit = best + tol * (u[b] + u[c])
        # DFS over simple paths from c to b with cost <= limit
        stack = [(c, [c], 0.0)]
        while stack:
            v, path, cost = stack.pop()
            if v == b:
                a = [0] * n
                for x, y in zip(path, path[1:]):
                    if (x, y) not in hard:
                        a[x] += 1
                        a[y] += 1
                a[b] = a[c] = 0
                bb = [0] * n
                bb[b] = bb[c] = 1
                rows.add((tuple(a), tuple(bb)))
                continue
            for w2 in out[v]:
                if w2 in path:
                    continue
                cw = 0 if (v, w2) in hard else s[v] + s[w2]
                if cost + cw + d[w2] <= limit:
                    stack.append((w2, path + [w2], cost + cw))
    return sorted(rows)


def refine(rows, u, t, iters=60):
    n = len(u)
    x = [mp.mpf(float(v)) for v in u] + [mp.mpf(t)]
    scale = sum(x[:n])
    x = [v / scale for v in x[:n]] + [x[n]]
    for _ in range(iters):
        F, J = [], []
        for a, b in rows:
            F.append(sum((a[i] - x[n] * b[i]) * x[i] for i in range(n)))
            J.append([a[i] - x[n] * b[i] for i in range(n)] +
                     [-sum(b[i] * x[i] for i in range(n))])
        F.append(sum(x[:n]) - 1)
        J.append([1] * n + [0])
        Fm, Jm = mp.matrix(F), mp.matrix(J)
        # least squares step
        dx = mp.lu_solve(Jm.T * Jm, Jm.T * Fm)
        x = [x[i] - dx[i] for i in range(n + 1)]
        if mp.norm(dx) < mp.mpf(10) ** (-70):
            break
    res = max(abs(v) for v in F)
    return x, res


def identify(t, maxdeg):
    X = sp.Symbol("x")
    for deg in range(1, maxdeg + 1):
        c = mp.findpoly(t, deg, maxcoeff=10 ** 8)
        if c:
            p = sp.Poly(sum(int(ci) * X ** (deg - k) for k, ci in enumerate(c)), X)
            for f, _ in sp.factor_list(p.as_expr())[1]:
                fp = sp.Poly(f, X)
                if abs(fp.eval(sp.Float(str(t), 60))) < 1e-40:
                    return fp
    return None


def analyse(m, edges, label=""):
    r = Ring(m, edges)
    t, _ = r.value(tol=1e-11)
    ok, u = r.feasible(t - 1e-8)
    rows = active_rows(m, sorted(edges), list(u), t)
    x, res = refine(rows, u, t)
    tt = x[-1]
    poly = identify(tt, m) if res < mp.mpf(10) ** (-50) else None
    print(f"{label} m={m} LP t={t:.12f} rows={len(rows)} residual={mp.nstr(res,3)}")
    print("   refined t =", mp.nstr(tt, 40))
    print("   min poly  =", poly.as_expr() if poly is not None else None)
    w = [v / min(x[:-1]) for v in x[:-1]]
    return tt, poly, w, rows


if __name__ == "__main__":
    sys.path.insert(0, __import__("os").environ.get("GARDENIA_REPO", "../Gardenia"))
    from theorem.gamma_exact import WITNESSES, EXAMPLES
    for m, (bits, _) in WITNESSES.items():
        analyse(m, edges_from_bits(bits, 2 * m), "witness")
    for m, (bits, _) in EXAMPLES.items():
        analyse(m, edges_from_bits(bits, 2 * m), "example")
    d = json.load(open("w4.json"))
    analyse(4, edges_from_orient(4, d["orient"]), "search")


def minors_poly(rows, n, tval, tries=12, seed=0):
    """gcd of random maximal minors of [A - tB; 1...1-normalisation-free] in t."""
    import random
    X = sp.Symbol("x")
    M = sp.Matrix([[a[i] - X * b[i] for i in range(n)] for a, b in rows])
    rng = random.Random(seed)
    g = None
    idx = list(range(len(rows)))
    for _ in range(tries):
        sub = sorted(rng.sample(idx, n)) if len(rows) > n else idx
        d = sp.Poly(sp.expand(M.extract(sub, list(range(n))).det(method="berkowitz")), X)
        if d.is_zero:
            continue
        g = d if g is None else sp.gcd(g, d)
        if g.degree() <= 1 and len(rows) > n:
            pass
    if g is None:
        return None
    for f, _ in sp.factor_list(g.as_expr())[1]:
        fp = sp.Poly(f, X)
        if fp.degree() >= 1 and abs(fp.eval(sp.Float(str(tval), 60))) < 1e-30 * max(1, max(abs(c) for c in fp.all_coeffs())):
            return fp
    return g


def _det_frac(M):
    from fractions import Fraction as Fr
    A = [[Fr(v) for v in row] for row in M]
    n = len(A)
    det = Fr(1)
    for k in range(n):
        p = next((i for i in range(k, n) if A[i][k] != 0), None)
        if p is None:
            return Fr(0)
        if p != k:
            A[k], A[p] = A[p], A[k]
            det = -det
        det *= A[k][k]
        for i in range(k + 1, n):
            f = A[i][k] / A[k][k]
            if f:
                for j in range(k, n):
                    A[i][j] -= f * A[k][j]
    return det


def minor_poly_interp(rows, sub, n):
    """Exact determinant polynomial of rows[sub] (A - xB) by interpolation."""
    from fractions import Fraction as Fr
    X = sp.Symbol("x")
    pts = [Fr(k, 1) for k in range(n + 1)]
    vals = []
    for x0 in pts:
        M = [[rows[r][0][i] - x0 * rows[r][1][i] for i in range(n)] for r in sub]
        vals.append(_det_frac(M))
    poly = sp.interpolate(list(zip([sp.Rational(p.numerator, p.denominator) for p in pts],
                                   [sp.Rational(v.numerator, v.denominator) for v in vals])), X)
    return sp.Poly(sp.expand(poly), X)


def exact_poly(rows, n, tval, tries=10, seed=0):
    import random
    X = sp.Symbol("x")
    rng = random.Random(seed)
    g = None
    for _ in range(tries):
        order = list(range(len(rows)))
        rng.shuffle(order)
        tg = 1.2345678
        sub, basis = [], np.zeros((0, n))
        for k in order:
            v = np.array([rows[k][0][i] - tg * rows[k][1][i] for i in range(n)])
            trial = np.vstack([basis, v])
            if np.linalg.matrix_rank(trial, 1e-9) > len(sub):
                basis, sub = trial, sub + [k]
            if len(sub) == n:
                break
        if len(sub) < n:
            return None
        d = minor_poly_interp(rows, sorted(sub), n)
        if d.is_zero:
            continue
        g = d if g is None else sp.gcd(g, d)
    if g is None:
        return None
    best = None
    g = g.clear_denoms()[1]
    for f, _ in sp.factor_list(g.as_expr())[1]:
        fp = sp.Poly(f, X).clear_denoms()[1]
        if fp.degree() < 1:
            continue
        val = abs(mp.polyval([mp.mpf(int(c)) for c in fp.all_coeffs()], tval))
        if best is None or val < best[0]:
            best = (val, fp)
    return best[1] if best else None

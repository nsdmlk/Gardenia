"""Numerical value g_T of one ring tournament, and local search over tournaments.

Model (paper2/GAMMA_EXACT.md, section 2): N = 2m vertices, forced free arcs
2i => 2i+1, designated arcs b = 2i+1 -> c = (b+1) mod N.  In the column of b
the scales are s_b = s_c = 0 and s_i = u_i otherwise; a non-forced arc i -> j
costs s_i + s_j.  g_T = sup_u min_b dist_b(c, b) / (u_b + u_c).

Feasibility of "g_T >= t" is an LP: u_i >= 1, potentials pi^b with
pi^b_b = 0, pi^b_i - pi^b_j <= cost_b(i, j) on every arc, pi^b_c >= t(u_b+u_c).
"""
import numpy as np
from itertools import combinations
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix


def ring_free(m):
    n = 2 * m
    ring = {(i, (i + 1) % n) for i in range(n)}
    free = [(i, j) for i, j in combinations(range(n), 2)
            if (i, j) not in ring and (j, i) not in ring]
    return ring, free


def edges_from_bits(bits, n):
    return {(i, j) if bit == "1" else (j, i) for i, row in enumerate(bits)
            for j, bit in enumerate(row, i + 1)}


def edges_from_orient(m, orient):
    """orient: array of +1/-1 per free pair (i<j): +1 means i->j."""
    ring, free = ring_free(m)
    e = set(ring)
    for (i, j), o in zip(free, orient):
        e.add((i, j) if o > 0 else (j, i))
    return e


class Ring:
    def __init__(self, m, edges):
        self.m, self.n = m, 2 * m
        self.edges = sorted(edges)
        n = self.n
        self.hard = {(i, i + 1) for i in range(0, n, 2)}
        cols = [(b, (b + 1) % n) for b in range(1, n, 2)]
        self.cols = cols
        # variable layout: u (n) then pi^k (n each)
        nv = n + n * len(cols)
        rows = []          # (coeff dict, rhs) for A x <= b with t-dependent part
        trow = []          # t coefficients: list of (row index, dict)
        for k, (b, c) in enumerate(cols):
            off = n + k * n
            for (i, j) in self.edges:
                if j == b and False:
                    pass
                d = {off + i: 1.0, off + j: -1.0}
                if (i, j) not in self.hard:
                    for v in (i, j):
                        if v not in (b, c):
                            d[v] = d.get(v, 0.0) - 1.0
                rows.append((d, 0.0, None))
            # pi_c >= t(u_b+u_c):  -pi_c + t u_b + t u_c <= 0
            rows.append(({off + c: -1.0}, 0.0, (b, c)))
        self.nv = nv
        A = lil_matrix((len(rows), nv))
        self.trows = []
        for r, (d, rhs, tc) in enumerate(rows):
            for v, a in d.items():
                A[r, v] = a
            if tc:
                self.trows.append((r, tc))
        self.A0 = csr_matrix(A)
        self.b = np.zeros(len(rows))
        bounds = [(1, None)] * n
        for k, (b, c) in enumerate(cols):
            for i in range(n):
                bounds.append((0, 0) if i == b else (None, None))
        self.bounds = bounds

    def feasible(self, t):
        A = self.A0.tolil()
        for r, (b, c) in self.trows:
            A[r, b] = t
            A[r, c] = t
        # objective: keep weights small (any feasible point works)
        cost = np.zeros(self.nv)
        cost[:self.n] = 1.0
        res = linprog(cost, A_ub=csr_matrix(A), b_ub=self.b,
                      bounds=self.bounds, method="highs")
        return res.status == 0, (res.x[:self.n] if res.status == 0 else None)

    def value(self, lo=0.5, hi=2.0, tol=1e-9):
        ok, u = self.feasible(lo)
        if not ok:
            return lo, None
        best = u
        while hi - lo > tol:
            mid = (lo + hi) / 2
            ok, u = self.feasible(mid)
            if ok:
                lo, best = mid, u
            else:
                hi = mid
        return lo, best


def price(m, edges, u):
    """Exact-ish (float) min over columns of dist_b(c,b)/(u_b+u_c) by Bellman-Ford."""
    n = 2 * m
    hard = {(i, i + 1) for i in range(0, n, 2)}
    out = []
    for b in range(1, n, 2):
        c = (b + 1) % n
        s = list(u)
        s[b] = s[c] = 0
        d = [np.inf] * n
        d[b] = 0
        for _ in range(n):
            for (i, j) in edges:
                w = 0 if (i, j) in hard else s[i] + s[j]
                if d[j] + w < d[i]:
                    d[i] = d[j] + w
        out.append(d[c] / (u[b] + u[c]))
    return min(out)


if __name__ == "__main__":
    import sys
    sys.path.insert(0, __import__("os").environ.get("GARDENIA_REPO", "../Gardenia"))
    from theorem.gamma_exact import WITNESSES, EXAMPLES
    for m, (bits, _) in WITNESSES.items():
        r = Ring(m, edges_from_bits(bits, 2 * m))
        v, u = r.value()
        print(m, "witness g_T =", v, "check", price(m, r.edges, u))
    for m, (bits, _) in EXAMPLES.items():
        r = Ring(m, edges_from_bits(bits, 2 * m))
        v, u = r.value()
        print(m, "example tournament g_T =", v, "check", price(m, r.edges, u))

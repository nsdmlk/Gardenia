"""Certified rational lower bound: LP weights rounded to integers, exact price in Fractions.

Usage: python3 verify_rational.py best.json m [scale]
Prints min over columns of dist_b(c,b)/(u_b+u_c) computed exactly (Bellman-Ford on integers).
"""
import json, sys
from fractions import Fraction as Q
from gamma_lp import Ring, edges_from_orient

d = json.load(open(sys.argv[1])); m = int(sys.argv[2])
scale = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
n = 2 * m
edges = sorted(edges_from_orient(m, d["orient"]))
r = Ring(m, edges); t, _ = r.value(tol=1e-11)
ok, u = r.feasible(t - 3e-9)
w = [round(x / min(u) * scale) for x in u]
hard = {(i, i + 1) for i in range(0, n, 2)}
best = None
for b in range(1, n, 2):
    c = (b + 1) % n
    s = list(w); s[b] = s[c] = 0
    dist = [None] * n; dist[b] = 0
    for _ in range(n):
        for (i, j) in edges:
            if dist[j] is None:
                continue
            y = dist[j] + (0 if (i, j) in hard else s[i] + s[j])
            if dist[i] is None or y < dist[i]:
                dist[i] = y
    p = Q(dist[c], w[b] + w[c])
    best = p if best is None or p < best else best
print(f"m={m}: certified rational lower bound {best} = {float(best):.12f}")
print("weights", w)
json.dump({"m": m, "bound": [best.numerator, best.denominator], "weights": w,
           "bits": ["".join("1" if (i, j) in set(edges) else "0" for j in range(i + 1, n)) for i in range(n - 1)]},
          open(f"rational_m{m}.json", "w"))

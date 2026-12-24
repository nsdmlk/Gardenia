"""Build a WITNESSES-style entry (tournament bits + active paths) for a ring.

Usage: python3 make_witness.py orient.json m out.json
The selected paths have rank n-1 at the refined optimum and a positive kernel.
"""
import json, random, sys
import numpy as np
import mpmath as mp
from gamma_lp import Ring, edges_from_orient
import exact_poly as E


def active_paths(m, edges, u, t, tol=1e-6):
    n = 2 * m
    hard = {(i, i + 1) for i in range(0, n, 2)}
    out = {i: [] for i in range(n)}
    for (i, j) in edges:
        out[i].append(j)
    paths = []
    for b in range(1, n, 2):
        c = (b + 1) % n
        s = list(u); s[b] = s[c] = 0.0
        d = [np.inf] * n; d[b] = 0
        for _ in range(n):
            for (i, j) in edges:
                w = 0 if (i, j) in hard else s[i] + s[j]
                d[i] = min(d[i], d[j] + w)
        if d[c] / (u[b] + u[c]) > t + 1e-5:
            continue
        limit = d[c] + tol * (u[b] + u[c])
        stack = [(c, [c], 0.0)]
        while stack:
            v, path, cost = stack.pop()
            if v == b:
                paths.append(path); continue
            for w2 in out[v]:
                if w2 in path: continue
                cw = 0 if (v, w2) in hard else s[v] + s[w2]
                if cost + cw + d[w2] <= limit:
                    stack.append((w2, path + [w2], cost + cw))
    return paths


def row(path, n, t):
    hard = {(i, i + 1) for i in range(0, n, 2)}
    a = [0] * n
    for x, y in zip(path, path[1:]):
        if (x, y) not in hard:
            a[x] += 1; a[y] += 1
    a[path[0]] = a[path[-1]] = 0
    return np.array([a[i] - t * (i in (path[0], path[-1])) for i in range(n)])


def main():
    d = json.load(open(sys.argv[1])); m = int(sys.argv[2]); n = 2 * m
    edges = edges_from_orient(m, d["orient"])
    r = Ring(m, edges); t, _ = r.value(tol=1e-11); ok, u = r.feasible(t - 1e-8)
    rows = E.active_rows(m, sorted(edges), list(u), t)
    x, res = E.refine(rows, u, t)
    ts = float(x[-1]); us = np.array([float(v) for v in x[:-1]])
    paths = active_paths(m, sorted(edges), list(u), t)
    rng = random.Random(0)
    for attempt in range(3000):
        rng.shuffle(paths)
        sel, B = [], np.zeros((0, n))
        for p in paths:
            T = np.vstack([B, row(p, n, ts)])
            if np.linalg.matrix_rank(T, 1e-7) > len(sel):
                B, sel = T, sel + [p]
            if len(sel) == n - 1: break
        if len(sel) < n - 1: continue
        ker = np.linalg.svd(B)[2][-1]
        ker = ker / ker[np.argmax(abs(ker))]
        from gamma_lp import price
        if (ker > 1e-6).all() and price(m, sorted(edges), list(ker / ker.min())) >= ts - 1e-9:
            bits = ["".join("1" if (i, j) in edges else "0" for j in range(i + 1, n)) for i in range(n - 1)]
            json.dump({"m": m, "t": ts, "bits": bits, "paths": sel,
                       "u": list(ker / ker.min())}, open(sys.argv[3], "w"), indent=1)
            print("ok", ts, np.round(ker / ker.min(), 6)); return
    print("no positive basis found")


if __name__ == "__main__":
    main()

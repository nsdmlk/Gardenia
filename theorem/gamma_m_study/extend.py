"""Grow a good (m-1)-pair ring into an m-pair ring by duplicating a pair, then climb.

Usage: python3 extend.py src.json m seed [tries]
src.json holds {"m":..., "orient": [...]} for m-1 pairs.
"""
import json
import random
import sys
from gamma_lp import Ring, ring_free, edges_from_orient
from search import climb, orient_from_edges


def insert_pair(m0, edges, p, flip_inner=False):
    """Insert a copy of pair p right after it. Returns edges on 2(m0+1) vertices."""
    n0 = 2 * m0
    # old vertex v -> new index
    def new(v):
        return v if v <= 2 * p + 1 else v + 2
    x, y = 2 * p + 2, 2 * p + 3  # copies of 2p and 2p+1
    src = {x: 2 * p, y: 2 * p + 1}
    E = set()
    for (i, j) in edges:
        E.add((new(i), new(j)))
    n = n0 + 2
    # remove old ring arc 2p+1 -> 2p+2(old) which is now (2p+1, 2p+4)
    for v in (x, y):
        for w in range(n):
            if w in (x, y):
                continue
            sv, sw = src[v], w
            if sw in (2 * p, 2 * p + 1):
                continue  # decided below
            ow = w if w <= 2 * p + 1 else w - 2
            if (sv, ow) in edges:
                E.add((v, w))
            else:
                E.add((w, v))
    E.add((x, y))
    # ring arcs
    E.add((2 * p + 1, x))
    E.add((y, (2 * p + 4) % n))
    E.discard((x, 2 * p + 1)); E.discard(((2 * p + 4) % n, y))
    # remaining relations between copies and originals
    for a, b in [(2 * p, x), (2 * p, y), (2 * p + 1, y)]:
        if (a, b) not in E and (b, a) not in E:
            E.add((a, b) if not flip_inner else (b, a))
    # sanity: tournament
    for i in range(n):
        for j in range(i + 1, n):
            assert ((i, j) in E) != ((j, i) in E), (i, j)
    return E


def main():
    src = json.load(open(sys.argv[1]))
    m = int(sys.argv[2])
    seed = int(sys.argv[3])
    rng = random.Random(seed)
    m0 = m - 1
    edges0 = edges_from_orient(m0, src["orient"])
    best = (0, None)
    for p in range(m0):
        for flip in (False, True):
            E = insert_pair(m0, edges0, p, flip)
            orient = orient_from_edges(m, E)
            v0 = Ring(m, E).value()[0]
            val, orient, u = climb(m, orient, rng, max_plateau=60)
            print(f"m={m} insert after {p} flip={flip}: start {v0:.10f} -> {val:.12f}", flush=True)
            if val > best[0]:
                best = (val, list(orient))
                json.dump({"m": m, "value": val, "orient": best[1]},
                          open(f"ext_m{m}_s{seed}.json", "w"))
    print("BEST", m, best[0])


if __name__ == "__main__":
    main()

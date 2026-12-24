"""Hill climbing / annealing over ring tournaments to get lower bounds on gamma_m.

Usage: python3 search.py m restarts seed [start_bits_json]
A neighbour is accepted when the LP stays feasible at (current value + eps),
so each neighbour costs one LP.
"""
import json
import random
import sys
import numpy as np
from gamma_lp import Ring, ring_free, edges_from_orient

EPS = 1e-7


def orient_from_edges(m, edges):
    _, free = ring_free(m)
    return [1 if (i, j) in edges else -1 for i, j in free]


def climb(m, orient, rng, max_plateau=200):
    r = Ring(m, edges_from_orient(m, orient))
    val, u = r.value()
    _, free = ring_free(m)
    idx = list(range(len(free)))
    plateau = 0
    improved = True
    while improved:
        improved = False
        rng.shuffle(idx)
        for k in idx:
            orient[k] *= -1
            rr = Ring(m, edges_from_orient(m, orient))
            ok, _ = rr.feasible(val + EPS)
            if ok:
                val, u = rr.value(lo=val, hi=2.0)
                improved = True
                break
            # plateau move: equal value allowed sometimes
            if plateau < max_plateau and rng.random() < 0.05:
                ok2, _ = rr.feasible(val - 1e-9)
                if ok2:
                    plateau += 1
                    continue  # keep flip (sideways)
            orient[k] *= -1
        if not improved and plateau < max_plateau:
            # random kick of 2 flips then continue if not worse
            for _ in range(3):
                ks = rng.sample(range(len(free)), 2)
                for k in ks:
                    orient[k] *= -1
                rr = Ring(m, edges_from_orient(m, orient))
                ok, _ = rr.feasible(val - 1e-9)
                if ok:
                    plateau += 1
                    improved = True
                    break
                for k in ks:
                    orient[k] *= -1
    return val, orient, u


def main():
    m = int(sys.argv[1])
    restarts = int(sys.argv[2])
    seed = int(sys.argv[3])
    starts = []
    if len(sys.argv) > 4:
        starts = json.load(open(sys.argv[4]))
    rng = random.Random(seed)
    _, free = ring_free(m)
    best = (0, None, None)
    for r in range(restarts):
        if r < len(starts):
            orient = list(starts[r])
        else:
            orient = [rng.choice([1, -1]) for _ in free]
        val, orient, u = climb(m, orient, rng)
        print(f"m={m} restart {r}: {val:.12f}", flush=True)
        if val > best[0]:
            best = (val, list(orient), list(u))
    print("BEST", m, best[0])
    json.dump({"m": m, "value": best[0], "orient": best[1], "u": best[2]},
              open(f"best_m{m}_s{seed}.json", "w"))


if __name__ == "__main__":
    main()

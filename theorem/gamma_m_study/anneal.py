"""Threshold-accepting annealing over ring tournaments (lower bounds for gamma_m).

Usage: python3 anneal.py start.json m seconds seed
start.json: {"orient": [...]} for m pairs.  A flip is accepted when the LP is
feasible at (current - tau); tau decays from 0.01 to 0.
"""
import json, random, sys, time
from gamma_lp import Ring, ring_free, edges_from_orient


def main():
    d = json.load(open(sys.argv[1])); m = int(sys.argv[2])
    secs = float(sys.argv[3]); rng = random.Random(int(sys.argv[4]))
    orient = list(d["orient"]); _, free = ring_free(m)
    cur = Ring(m, edges_from_orient(m, orient)).value(tol=1e-9)[0]
    best, best_o = cur, list(orient)
    t0 = time.time(); it = 0
    while time.time() - t0 < secs:
        frac = (time.time() - t0) / secs
        tau = 0.01 * (1 - frac) ** 2
        ks = rng.sample(range(len(free)), 1 if rng.random() < 0.7 else 2)
        for k in ks: orient[k] *= -1
        r = Ring(m, edges_from_orient(m, orient))
        ok, _ = r.feasible(cur - tau)
        if ok:
            cur = r.value(lo=max(1.0, cur - tau - 1e-6), hi=2.0, tol=1e-9)[0]
            if cur > best + 1e-9:
                best, best_o = cur, list(orient)
                print(f"{time.time()-t0:7.1f}s best {best:.12f}", flush=True)
                json.dump({"m": m, "value": best, "orient": best_o},
                          open(f"ann_m{m}_s{sys.argv[4]}.json", "w"))
        else:
            for k in ks: orient[k] *= -1
        it += 1
    print("DONE", m, best, "iters", it)


if __name__ == "__main__":
    main()

"""Upper certificates for k-pair rings with paths of ANY length (lazy path generation).

The repo's verifier (theorem/gamma_exact.py) accepts leaf paths with at most two
paid arcs. For k = 7 that relaxation is too weak (an orientation with true value
1.4305 survives it). Here a leaf may use any simple back path built from fixed
arcs, and the exact check reuses the repo's `dependence` and `Root` code.

Search : python3 gamma_tree.py search k "c0,...,cd" lo thr out.json [seconds]
Verify : python3 gamma_tree.py verify k "c0,...,cd" lo tree.json

Tree format (pre-order): int z>0 = split on free pair z (1-based, lexicographic),
first branch i->j (i<j), then j->i.  A leaf is a list of items: int i>=0 means
u_i > 0, int -i means u_i - u_0 > 0, list [b, v0, v1, ..., b] means the simple
path v0=c ~> b in column b must cost more than t(u_b+u_c).
"""
import json
import sys
import time
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

REPO = Path(__import__("os").environ.get("GARDENIA_REPO", "../Gardenia"))
sys.path.insert(0, str(REPO))
import theorem.gamma_exact as G  # noqa: E402


def setup(k):
    n = 2 * k
    ring = {(i, (i + 1) % n) for i in range(n)}
    free = [(i, j) for i, j in combinations(range(n), 2)
            if (i, j) not in ring and (j, i) not in ring]
    hard = {(i, i + 1) for i in range(0, n, 2)}
    return n, ring, free, hard


def path_row(item, n, hard, known):
    """(a, bvec) with requirement (a - t*bvec) . u > 0; checks arcs are fixed."""
    a, bv = [0] * n, [0] * n
    if isinstance(item, int):
        G.require(abs(item) < n, "bad index")
        a[abs(item)] = 1
        if item < 0:
            a[0] = -1
        return a, bv
    b, path = item[0], item[1:]
    G.require(b % 2 == 1, "column must be an odd vertex")
    c = (b + 1) % n
    G.require(path[0] == c and path[-1] == b and len(set(path)) == len(path), "bad path")
    bv[b] = bv[c] = 1
    for x, y in zip(path, path[1:]):
        G.require((x, y) in known, "arc not fixed")
        if (x, y) not in hard:
            for v in (x, y):
                if v not in (b, c):
                    a[v] += 1
    return a, bv


# ----------------------------------------------------------------- exact check
def verify(k, coeffs, lo, tree):
    G.ROOTS[k] = (coeffs, Q(lo))
    root = G.Root(k)
    for _ in range(1500):   # sharper isolation than the repo's 60 halvings
        mid = (root.lo + root.hi) / 2
        if G.evaluate(root.p, mid) < 0:
            root.lo = mid
        else:
            root.hi = mid
    q = Q(lo)
    n, ring, free, hard = setup(k)
    nodes = iter(tree)
    count = [0, 0]

    def visit(known):
        node = next(nodes)
        if isinstance(node, int):
            G.require(1 <= node <= len(free), "bad split")
            a, b = free[node - 1]
            G.require((a, b) not in known and (b, a) not in known, "repeated split")
            return visit(known | {(a, b)}) + visit(known | {(b, a)})
        rows = [path_row(it, n, hard, known) for it in node]
        rational = [[q.denominator * x - q.numerator * y for x, y in zip(a, b)] for a, b in rows]
        if G.dependence(rational):
            count[0] += 1
        else:
            exact = [[root.linear(x, y) for x, y in zip(a, b)] for a, b in rows]
            G.require(G.dependence(exact, root), ("unproved leaf", node))
            count[1] += 1
        return 1 << (len(free) + n - len(known))

    G.require(visit(set(ring)) == 2 ** len(free) and list(nodes) == [], "incomplete tree")
    return tuple(count)


# ---------------------------------------------------------------- search (LP)
def make_exact(k, coeffs, lo):
    G.ROOTS[k] = (coeffs, Q(lo))
    root = G.Root(k)
    for _ in range(1500):
        mid = (root.lo + root.hi) / 2
        if G.evaluate(root.p, mid) < 0:
            root.lo = mid
        else:
            root.hi = mid
    q = Q(lo)
    n, ring, free, hard = setup(k)

    def exact_ok(items, known):
        rows = [path_row(it, n, hard, known) for it in items]
        rational = [[q.denominator * x - q.numerator * y for x, y in zip(a, b)] for a, b in rows]
        if G.dependence(rational):
            return True
        exact = [[root.linear(x, y) for x, y in zip(a, b)] for a, b in rows]
        try:
            return bool(G.dependence(exact, root))
        except ValueError:
            return False
    return exact_ok, float(root.lo)


def search(k, thr, seconds, exact_ok=None, troot=None):
    import numpy as np
    from scipy.optimize import linprog

    n, ring, free, hard = setup(k)
    t0 = time.time()
    sym = [i for i in range(n)] + [-i for i in range(1, n)]

    def rowvec(item, known):
        a, bv = path_row(item, n, hard, known)
        return np.array(a, float) - thr * np.array(bv, float)

    pool = {}            # path tuple -> required arcs (frozenset of non-ring arcs)
    proof = []
    stats = {"nodes": 0, "leaves": 0}

    def shortest(u, known_out, b):
        c = (b + 1) % n
        s = list(u); s[b] = s[c] = 0.0
        d = [float("inf")] * n; nxt = [None] * n; d[b] = 0.0
        for _ in range(n):
            ch = False
            for i in range(n):
                for j in known_out[i]:
                    w = 0.0 if (i, j) in hard else s[i] + s[j]
                    if d[j] + w < d[i] - 1e-15:
                        d[i] = d[j] + w; nxt[i] = j; ch = True
            if not ch:
                break
        if d[c] == float("inf"):
            return None, None
        path, v = [c], c
        while v != b:
            v = nxt[v]; path.append(v)
            if len(path) > n:
                return None, None
        return d[c] / (u[b] + u[c]), path

    def visit(known):
        if time.time() - t0 > seconds:
            raise TimeoutError
        stats["nodes"] += 1
        known_out = [[] for _ in range(n)]
        for (i, j) in known:
            known_out[i].append(j)
        while True:
            items = list(sym) + [list(p) for p, req in pool.items() if req <= known]
            A = np.array([rowvec(it, known) for it in items])
            lp = linprog(np.zeros(n), A_ub=-A, b_ub=-np.ones(len(A)),
                         bounds=[(None, None)] * n, method="highs")
            if lp.status == 2:
                dual = linprog(np.arange(len(A)) + 1.0, A_eq=np.vstack([A.T, np.ones(len(A))]),
                               b_eq=[0] * n + [1], bounds=[(0, None)] * len(A), method="highs-ds")
                if not dual.success:
                    raise RuntimeError(dual.message)
                leaf = [items[i] for i in np.flatnonzero(dual.x > 1e-11)]
                if exact_ok is None or exact_ok(leaf, known):
                    proof.append(leaf); stats["leaves"] += 1
                    return
                # retry the dual with rows evaluated at the root itself
                Ar = np.array([np.array(path_row(it, n, hard, known)[0], float)
                               - troot * np.array(path_row(it, n, hard, known)[1], float) for it in items])
                dual = linprog(np.arange(len(Ar)) + 1.0, A_eq=np.vstack([Ar.T, np.ones(len(Ar))]),
                               b_eq=[0] * n + [1], bounds=[(0, None)] * len(Ar), method="highs-ds")
                if dual.success:
                    leaf = [items[i] for i in np.flatnonzero(dual.x > 1e-12)]
                    if exact_ok(leaf, known):
                        proof.append(leaf); stats["leaves"] += 1; stats["retried"] = stats.get("retried", 0) + 1
                        return
                stats["split_more"] = stats.get("split_more", 0) + 1
                lp = linprog(np.zeros(n), A_ub=-Ar, b_ub=-np.ones(len(Ar)) * 1e-9,
                             bounds=[(1, None)] * n, method="highs")
                u = lp.x if lp.status == 0 else np.ones(n)
                break
            u = lp.x
            added = False
            for b in range(1, n, 2):
                pr, path = shortest(u, known_out, b)
                if path is not None and pr < thr - 1e-12:
                    key = tuple([b] + path)
                    if key not in pool:
                        req = frozenset((x, y) for x, y in zip(path, path[1:]) if (x, y) not in ring)
                        pool[key] = req
                        added = True
            if not added:
                break
        # branch: unknown pair whose orientation creates the most violated new paths
        best, bestscore = None, -1.0
        for z, (i, j) in enumerate(free, 1):
            if (i, j) in known or (j, i) in known:
                continue
            score = 0.0
            for e in ((i, j), (j, i)):
                known_out[e[0]].append(e[1])
                for b in range(1, n, 2):
                    pr, path = shortest(u, known_out, b)
                    if path is not None and pr < thr:
                        score += 1 + (thr - pr)
                known_out[e[0]].remove(e[1])
            if score > bestscore:
                best, bestscore = z, score
        if best is None:
            json.dump(sorted(known), open(f"counterexample_k{k}.json", "w"))
            raise RuntimeError("complete tournament survives: value >= threshold")
        proof.append(best)
        a, b = free[best - 1]
        visit(known | {(a, b)})
        visit(known | {(b, a)})

    visit(set(ring))
    return proof, stats


if __name__ == "__main__":
    mode, k = sys.argv[1], int(sys.argv[2])
    coeffs = tuple(int(c) for c in sys.argv[3].split(","))
    lo = sys.argv[4]
    if mode == "search":
        thr, out = float(sys.argv[5]), Path(sys.argv[6])
        secs = float(sys.argv[7]) if len(sys.argv) > 7 else 1e9
        t = time.time()
        ex, troot = make_exact(k, coeffs, lo)
        tree, st = search(k, thr, secs, ex, troot)
        print("search done", st, f"{time.time()-t:.1f}s", flush=True)
        out.write_text(json.dumps(tree, separators=(",", ":")))
        print("written", out, flush=True)
        print("exact leaves (rational, algebraic):", verify(k, coeffs, lo, tree), flush=True)
    else:
        tree = json.loads(Path(sys.argv[5]).read_text())
        print("exact leaves (rational, algebraic):", verify(k, coeffs, lo, tree))

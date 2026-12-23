"""Optional discovery of gamma trees, adapted from Maxim Kovalev's compact.py.

The numerical search proposes a tree only. Exact verification in gamma_exact
is required before writing. Run python -m theorem.gamma_discover 5 /tmp/tree.json.
"""

from argparse import ArgumentParser
from itertools import combinations, product
import json
from pathlib import Path

from .gamma_exact import upper


def discover(m):
    import numpy as np
    from scipy.optimize import linprog

    n = 2*m
    threshold = {4: 1.31, 5: 1.311287, 6: 1.41063}[m]
    ring = [(i, (i+1) % n) for i in range(n)]
    free = [(i, j) for i, j in combinations(range(n), 2)
            if (i, j) not in ring and (j, i) not in ring]
    idx = {e: sign*k for k, (i, j) in enumerate(free, 1)
           for e, sign in [((i, j), 1), ((j, i), -1)]}
    data = []

    def add(edges, cost, need, desc):
        if any((j, i) in ring or i == j for i, j in edges):
            return
        key = {idx[e] for e in edges if e in idx}
        if not any(-k in key for k in key):
            data.append((sorted(key), cost-threshold*need, desc))

    eye = np.eye(n, dtype=int)
    for i in range(0, n, 2):
        b, c = i+1, (i+2) % n
        need = eye[b]+eye[c]
        w = eye.copy()
        w[[b, c]] = 0
        for v, z in product([i, b], [c, c+1]):
            add([(z, v)], w[z]+w[v], need, [b, z, v])
            for a, d in [(i, i) for i in range(n)] + ring[::2]:
                add([(z, a), (d, v)], w[z]+w[v]+w[a]+w[d], need, [b, z, a, d, v])
    for i in range(n):
        add([], eye[i], 0, i)
    for i in range(1, n):
        add([], eye[i]-eye[0], 0, -i)
    keys, matrix, desc = zip(*data)
    matrix = np.array(matrix)
    literals = np.array([k+[0]*(2-len(k)) for k in keys])
    groups = {}
    for i, key in enumerate(keys):
        groups.setdefault(tuple(key), []).append(i)
    first = np.array([v[0] for v in groups.values()])
    order = np.array([i for v in groups.values() for i in v])
    starts = np.cumsum([0]+[len(v) for v in groups.values()])[:-1]
    proof = []
    state = np.zeros(2*len(free)+1, dtype=int)
    state[0] = 1

    def visit():
        status = state[literals]
        active = np.flatnonzero((status == 1).all(axis=1))
        a = matrix[active]
        lp = linprog(np.ones(n), -a, -np.ones(len(a)), method="highs")
        if lp.status == 2:
            dual = linprog(np.arange(len(a))+1, A_eq=np.vstack([a.T, np.ones(len(a))]),
                           b_eq=[0]*n+[1], method="highs-ds")
            if not dual.success:
                raise RuntimeError(dual.message)
            proof.append([desc[active[i]] for i in np.flatnonzero(dual.x > 1e-11)])
            return
        if not lp.success:
            raise RuntimeError(lp.message)
        # Split on an orientation that activates many threatened inequalities.
        wt = np.zeros(len(matrix))
        t = status[first]
        cost = np.minimum.reduceat((matrix @ lp.x)[order], starts)
        wt[first] = np.where((t < 0).any(axis=1), 0,
                             (1+np.clip(1-cost, 0, 5))*np.where(t.sum(axis=1) == 1, 10, 1))
        scores = np.bincount(abs(literals).ravel(), (wt[:, None]*(status == 0)).ravel())
        z = int(np.argmax(scores))
        if z == 0:
            raise RuntimeError("Unresolved orientation")
        proof.append(z)
        for k in [z, -z]:
            state[k], state[-k] = 1, -1
            visit()
        state[z] = state[-z] = 0

    visit()
    return proof


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("m", type=int, choices=(4, 5, 6))
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    tree = discover(args.m)
    print("Verified leaves", upper(args.m, tree))
    with args.destination.open("x") as out:
        json.dump(tree, out, separators=(",", ":"))

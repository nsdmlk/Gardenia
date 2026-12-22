"""Fixed-offset common orders: cycle search and exact witnesses.

Run python -m theorem.cycle_search for an exact, standard-library audit.
Add --search for the SciPy experiment, whose floating-point results are
deliberately kept separate from the rational certificates. See paper2/FRONTIER.md.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product

from .weighted import fit_weighted


def five_rows(r, t):
    """One compulsory comparison. For (r+1)/(2r) <= t <= 1 see the proof."""
    h, g, f = r + 1, r + t, 2*r + 1 + t
    v, j, ell = h + 2*r*t, 1 + r*t, r + r*t
    x = [[0, g, v, v], [f, 0, j, ell], [h, f, 0, 0],
         [h, g, v, 0], [h, g, v, 0]]
    s = [[1, r, r, 1], [t, t, r*t, r*t], [r, 1, 1, r],
         [r, r, 1, r], [r, r, r, 1]]
    return x, s, [(3, 4)]


def blocks(m):
    return [(2*i, 2*i + 1) for i in range(m)]


def cycle(m):
    return [(2*i + 1, (2*i + 2) % (2*m)) for i in range(m)]


def subset_optimum(x, s, arcs):
    """Independent exact recursion on ideals. Append the LAST row each time."""
    n = len(x)
    succ = [0]*n
    for i, j in arcs:
        succ[i] |= 1 << j
    cost = {
        (i, j): max([Q(0)] + [Q(a-b, v+w) for a, b, v, w in
                               zip(x[i], x[j], s[i], s[j], strict=True)])
        for i in range(n) for j in range(n)
    }

    @cache
    def opt(mask):
        if not mask:
            return Q(0)
        rows = [i for i in range(n) if mask & (1 << i)]
        return min(max(opt(mask ^ (1 << j)), max(cost[i, j] for i in rows))
                   for j in rows if not succ[j] & mask)

    return opt((1 << n) - 1)


# Upper triangle of a cheap tournament. A one selects the smaller index first.
TOUR = ("11111100000", "1111100000", "111000010", "11111110", "1111010",
        "111110", "11110", "1110", "111", "11", "1")
UNITS = (1000000, 1000000, 1293096, 1258505, 1078450, 1078450,
         1078450, 1090826, 1050381, 1050381, 1371196, 1393410)


def six_tournament():
    return {(i, j) if bit == "1" else (j, i)
            for i, row in enumerate(TOUR) for j, bit in enumerate(row, i + 1)}


def six_blocks():
    """Realize the stored tournament by exact shortest distances to each tail."""
    tour = six_tournament()
    arcs = blocks(6)
    x, s = [[] for _ in UNITS], [[] for _ in UNITS]
    for b, c in cycle(6):
        w = [v if i in (b, c) else 2*v for i, v in enumerate(UNITS)]
        # The tournament contains the full directed ring, so all distances exist.
        dist = [float("inf")]*len(w)
        dist[b] = 0
        for _ in range(len(w) - 1):
            for i, j in tour:
                length = 0 if (i, j) in arcs else w[i] + w[j]
                dist[i] = min(dist[i], length + dist[j])
        for i, a in enumerate(dist):
            if not isinstance(a, int):
                raise ValueError("Unreachable vertex")
            x[i].append(a)
            s[i].append(w[i])
    return x, s, arcs


def audit():
    for label, data, witness, expected in (
        ("five", five_rows(2, Q(5, 6)), [(0, 1), (1, 2), (2, 3), (4, 0)], Q(19, 6)),
        ("six blocks", six_blocks(), cycle(6), Q(3859267, 1146548)),
    ):
        x, s, arcs = data
        fit = fit_weighted(x, s, arcs)
        prices = [Q(x[c][j]-x[b][j], s[b][j]+s[c][j])
                  for j, (b, c) in enumerate(witness)]
        if not (fit.pair == 1 and min(prices) == fit.radius ==
                subset_optimum(x, s, arcs) == expected):
            raise AssertionError(label)
        print(f"{label}: P={fit.pair}, E={expected}, order={fit.order}")
        print("cycle:", " ".join(map(str, prices)))


def free_pairs(m):
    known = set(blocks(m) + cycle(m))
    return [(i, j) for i, j in combinations(range(2*m), 2)
            if (i, j) not in known and (j, i) not in known]


def margin(m, r, target, tournament=None):
    """Maximize a common strict slack, by LP if oriented or MILP otherwise.

    Each column witnesses one prescribed numerical edge. The returned value
    is only a search diagnostic, never an exact certificate.
    """
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, linprog, milp

    n = 2*m
    pairs = free_pairs(m)
    binary = 0 if tournament is not None else len(pairs)
    # u, column-major x, common slack, binary orientation variables.
    dim = n + m*n + 1 + binary
    eye = np.eye(dim)
    u, x = eye[:n], eye[n:n+m*n].reshape(m, n, dim)
    slack = eye[n+m*n]
    cap = 4*r
    lhs, rhs = [u.sum(axis=0)], [1]
    for v in u:
        lhs.append(slack - v)
        rhs.append(0)
    if tournament is not None:
        if not set(cycle(m) + blocks(m)) <= tournament or any(
            ((i, j) in tournament) == ((j, i) in tournament) for i, j in pairs
        ):
            raise ValueError("Expected a tournament containing the ring")
    for col, (b, c) in zip(x, cycle(m)):
        scales = r*u
        scales[b], scales[c] = u[b], u[c]
        lhs.append(col[b] - col[c] + target*(u[b]+u[c]) + slack)
        rhs.append(0)
        for i, j in blocks(m):
            lhs.append(col[i] - col[j])
            rhs.append(0)
        for i, j in cycle(m):
            lhs.append(col[i] - col[j] - scales[i] - scales[j])
            rhs.append(0)
        for k, (i, j) in enumerate(pairs):
            diff, tol = col[i]-col[j], scales[i]+scales[j]
            if tournament is None:
                switch = cap*eye[n+m*n+1+k]
                lhs.extend([diff - tol - switch, -diff - tol + switch])
                rhs.extend([0, cap])
            else:
                lhs.append((diff if (i, j) in tournament else -diff) - tol)
                rhs.append(0)
    ub = np.r_[np.ones(n), np.full(m*n, cap), np.ones(1+binary)]
    if tournament is None:
        integrality = np.zeros(dim)
        integrality[-binary:] = 1
        result = milp(-slack, integrality=integrality, bounds=Bounds(0, ub),
                      constraints=LinearConstraint(np.asarray(lhs), -np.inf, rhs),
                      options={"mip_rel_gap": 0.0})
    else:
        result = linprog(-slack, A_ub=lhs, b_ub=rhs, bounds=[(0, v) for v in ub])
    if not result.success:
        raise RuntimeError(result.message)
    return -result.fun


def search():
    known = set(blocks(3) + cycle(3))
    pairs = free_pairs(3)
    objectives = []
    for bits in product((0, 1), repeat=len(pairs)):
        tour = known | {(j, i) if bit else (i, j) for (i, j), bit in zip(pairs, bits)}
        objectives.append(margin(3, 2, 3, tour))
    print(f"3 blocks, LPs={len(objectives)}, max slack={max(objectives):.9g}")
    print(f"4 blocks, MILP slack at 3: {margin(4, 2, 3):.9g}")
    for t in (3.36598, 3.366):
        print(f"6 blocks, stored tournament, LP slack at {t}: "
              f"{margin(6, 2, t, six_tournament()):.9g}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--search", action="store_true", help="also run numerical LP/MILP")
    args = parser.parse_args()
    audit()
    if args.search:
        search()

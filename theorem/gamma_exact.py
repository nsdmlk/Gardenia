"""Check the exact values of gamma_5 and gamma_6 with integer arithmetic.

Run with python -m theorem.gamma_exact. The trees encode a split on a free
edge or a list of necessary inequalities at a leaf. No LP solver is trusted.
See paper2/GAMMA_EXACT.md for the reduction and the algebraic certificates.
"""

from fractions import Fraction as Q
from functools import reduce
from itertools import combinations
import json
from math import gcd
from pathlib import Path


DATA = Path(__file__).parent / "paper2" / "gamma-certificates"
# Polynomial coefficients in ascending powers, rational lower isolation points.
ROOTS = {
    4: ((-131, 100), Q(131, 100)),  # enough to exclude shorter cycles
    5: ((-16, -20, -1, 9, 8), Q(1311286, 10**6)),
    6: ((-32, -76, -45, 9, 26, 18), Q(1410629, 10**6)),
}
# Upper triangular tournament bits. The selected paths supply equations for
# the weights. All paths will be checked independently by shortest distances.
WITNESSES = {
    5: (("111111000", "11111000", "1110000", "111111", "11111",
         "1111", "111", "11", "1"),
        [[6, 7, 1, 5], [4, 8, 2, 3], [0, 6, 9], [6, 2, 3, 5],
         [0, 5, 9], [4, 9, 2, 3], [6, 7, 0, 1, 5], [2, 3, 9, 1],
         [0, 4, 5, 9], [8, 0, 1, 6, 7]]),
    6: (("11111100000", "1111100000", "111000010", "11111110", "1111010",
         "111110", "11110", "1110", "111", "11", "1"),
        [[4, 8, 2, 3], [6, 2, 3, 5], [2, 3, 9, 1], [8, 1, 6, 7],
         [6, 7, 0, 1, 5], [2, 3, 8, 9, 1], [4, 10, 11, 3],
         [6, 7, 1, 5], [10, 11, 5, 9], [0, 4, 10, 11],
         [10, 11, 4, 5, 9], [0, 6, 10, 11]]),
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def evaluate(p, x):
    return reduce(lambda a, b: a*x+b, reversed(p), 0)


class Root:
    """An isolated positive root. Arithmetic uses integer polynomial vectors."""

    def __init__(self, m):
        coeff, lo = ROOTS[m]
        require(len(coeff) >= 2 and coeff[-1] and lo > 0, "invalid polynomial or endpoint")
        # Normalize the leading coefficient for pseudo-division. The local
        # direction of crossing is a separate property of this root.
        self.p = tuple(coeff) if coeff[-1] > 0 else tuple(-v for v in coeff)
        self.degree = len(self.p)-1
        self.zero = (0,)*self.degree
        self.one = (1,)+self.zero[1:]
        self.x = (0, 1)+self.zero[2:] if self.degree > 1 else None
        self.lo, self.hi = lo, lo + Q(1, 10**6)
        derivative = tuple(i*c for i, c in enumerate(self.p) if i)
        a, b = self.bounds(derivative)
        require(a > 0 or b < 0, "derivative does not certify uniqueness")
        self.direction = 1 if a > 0 else -1
        require(self.direction*evaluate(self.p, self.lo) <= 0 <
                self.direction*evaluate(self.p, self.hi), "bad interval")
        self.refine(60)

    def refine(self, steps):
        for _ in range(steps):
            mid = (self.lo+self.hi)/2
            if self.direction*evaluate(self.p, mid) < 0:
                self.lo = mid
            else:
                self.hi = mid

    def bounds(self, v):
        """Interval Horner evaluation on a positive rational interval."""
        a = b = 0
        for c in reversed(v):
            a = a*(self.lo if a >= 0 else self.hi)+c
            b = b*(self.hi if b >= 0 else self.lo)+c
        return a, b

    def sign(self, v):
        if not any(v):
            return 0
        for steps in (0, 100, 300, 1100):
            self.refine(steps)
            a, b = self.bounds(v)
            if a > 0 or b < 0:
                return 1 if a > 0 else -1
        raise ValueError("unresolved sign")

    def product(self, a, b):
        # Fixed positive multiplier p[-1]**(degree-1) for EVERY product.
        d = self.degree
        r = [0]*(2*d-1)
        for i, v in enumerate(a):
            if v:
                for j, w in enumerate(b):
                    r[i+j] += v*w
        for k in range(d-2, -1, -1):
            lead = r.pop()
            r = [x*self.p[-1] for x in r]
            for j in range(d):
                r[k+j] -= lead*self.p[j]
        return tuple(r)

    def linear(self, a, b):
        return (a, -b)+self.zero[2:]


def minus(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b, strict=True))


def dependence(rows, root=None):
    """Return a nonnegative left null vector if encountered in elimination."""
    size = len(rows)
    width = len(rows[0])
    basis = {}
    zero, one = (root.zero, root.one) if root else (0, 1)
    for i, initial in enumerate(rows):
        v = list(initial)+[one if j == i else zero for j in range(size)]
        for j in range(width):
            if v[j] == zero:
                continue
            if j not in basis:
                basis[j] = v
                break
            other = basis[j]
            a, b = other[j], v[j]
            if root:
                v = [minus(root.product(a, x), root.product(b, y))
                     for x, y in zip(v, other)]
                g = gcd(*(c for z in v for c in z)) or 1
                v = [tuple(c//g for c in z) for z in v]
            else:
                v = [a*x-b*y for x, y in zip(v, other)]
                g = gcd(*v) or 1
                v = [x//g for x in v]
        else:
            coeff = v[width:]
            if root:
                signs = [root.sign(x) for x in coeff]
                if max(signs) <= 0 and min(signs) < 0:
                    coeff = [minus(zero, x) for x in coeff]
                    signs = [-v for v in signs]
                if min(signs) >= 0 and max(signs) > 0:
                    for col in zip(*rows):
                        require(reduce(plus, map(root.product, coeff, col)) == zero,
                                "algebraic null vector")
                    return coeff
            elif (min(coeff) >= 0 and max(coeff) > 0) or (max(coeff) <= 0 and min(coeff) < 0):
                require(all(sum(x*y for x, y in zip(coeff, col)) == 0
                            for col in zip(*rows)), "rational null vector")
                return coeff
    return None


def constraints(desc, n, known):
    """Coefficients a,b for (a - t b)u > 0, with u[0] the unique minimum."""
    a, b = [0]*n, [0]*n
    if isinstance(desc, int):
        require(abs(desc) < n, "invalid weight index")
        a[abs(desc)] = 1
        if desc < 0:
            a[0] = -1
        return a, b
    require(len(desc) in (3, 5) and all(0 <= i < n for i in desc), "bad path")
    tail, w, *mid, v = desc
    head = (tail+1) % n
    require(tail % 2 and w in (head, head+1) and v in (tail-1, tail), "bad ends")
    b[tail] = b[head] = 1
    if mid:
        i, j = mid
        require(i == j or (i % 2 == 0 and j == i+1), "bad free step")
        edges = [(w, i), (j, v)]
    else:
        edges = [(w, v)]
    for edge in edges:
        require(edge in known, "orientation not fixed")
        for i in edge:
            a[i] += 1-b[i]
    return a, b


def upper(m, tree=None):
    n = 2*m
    ring = {(i, (i+1) % n) for i in range(n)}
    free = [(i, j) for i, j in combinations(range(n), 2)
            if (i, j) not in ring and (j, i) not in ring]
    if tree is None:
        tree = json.loads((DATA / f"gmt{m}.json").read_text())
    nodes = iter(tree)
    root = Root(m)
    q = ROOTS[m][1]
    count = [0, 0]

    def visit(known):
        node = next(nodes)
        if isinstance(node, int):
            require(1 <= node <= len(free), "bad split")
            a, b = free[node-1]
            require((a, b) not in known and (b, a) not in known, "repeated split")
            return visit(known | {(a, b)}) + visit(known | {(b, a)})
        rows = [constraints(d, n, known) for d in node]
        rational = [[q.denominator*x-q.numerator*y for x, y in zip(a, b)]
                    for a, b in rows]
        if dependence(rational):
            count[0] += 1
        else:
            require(root.degree > 1, "unproved rational leaf")
            exact = [[root.linear(x, y) for x, y in zip(a, b)] for a, b in rows]
            require(dependence(exact, root), ("unproved algebraic leaf", node))
            count[1] += 1
        return 1 << (len(free)+n-len(known))

    require(visit(ring) == 2**len(free) and list(nodes) == [], "incomplete tree")
    return tuple(count)


def tournament(bits, n):
    edges = {(i, j) if bit == "1" else (j, i) for i, row in enumerate(bits)
             for j, bit in enumerate(row, i+1)}
    require(all(len(row) == n-i-1 for i, row in enumerate(bits))
            and len(bits) == n-1, "bad tournament")
    require(all((i, (i+1) % n) in edges for i in range(n)), "missing ring")
    return edges


def lower(m):
    n, root = 2*m, Root(m)
    bits, paths = WITNESSES[m]
    edges = tournament(bits, n)
    hard = {(i, i+1) for i in range(0, n, 2)}
    system = []
    for path in paths:
        a = [0]*n
        for i, j in zip(path, path[1:]):
            require((i, j) in edges, "invalid path")
            if (i, j) not in hard:
                a[i] += 1
                a[j] += 1
        a[path[0]] = a[path[-1]] = 0
        system.append([root.linear(x, int(i in (path[0], path[-1])))
                       for i, x in enumerate(a)])
    u = dependence(list(zip(*system)), root)
    require(u and all(root.sign(v) > 0 for v in u), "nonpositive weights")
    for b in range(1, n, 2):
        c = (b+1) % n
        d = [None]*n
        d[b] = root.zero
        w = u.copy()
        w[b] = w[c] = root.zero
        for _ in range(n-1):
            changed = False
            for i, j in edges:
                if d[j] is None:
                    continue
                y = d[j] if (i, j) in hard else plus(d[j], plus(w[i], w[j]))
                if d[i] is None or root.sign(minus(y, d[i])) < 0:
                    d[i] = y
                    changed = True
            if not changed:
                break
        require(root.sign(minus(root.product(root.one, d[c]),
                                root.product(root.x, plus(u[b], u[c])))) >= 0,
                "short return path")
    return u



def check_factors():
    """Verify the modular factorization data used in the Galois argument."""
    from itertools import product

    for m, p in [(5, 3), (6, 19)]:
        poly = ROOTS[m][0]
        require(poly[-1] % p, "degree drop")
        # A reducible quartic or quintic has a monic factor of degree 1 or 2.
        for k in (1, 2):
            for low in product(range(p), repeat=k):
                rem = list(poly)
                while len(rem) > k:
                    top = rem.pop()
                    for j, coeff in enumerate(low):
                        rem[j-k] = (rem[j-k]-top*coeff) % p
                require(any(rem), ("unexpected factor", low, p))

    poly = ROOTS[6][0]
    factors = ((3, 1), (6, 1), (9, 1), (4, 8, 1))
    # Degree < 17, so comparing the 17 values certifies polynomial equality.
    for x in range(17):
        value = reduce(lambda a, b: a*evaluate(b, x), factors, 1)
        require((evaluate(poly, x)-value) % 17 == 0, "wrong factorization mod 17")
        require(evaluate(factors[-1], x) % 17, "reducible quadratic")


# Additional lower bounds only. These use all paths with integer lengths.
EXAMPLES = {
    7: (("1111010001000", "111010111000", "11111111000", "1111111010",
         "111110000", "11111111", "1110000", "111111", "11111", "1111",
         "111", "11", "1"),
        (105628248, 105628248, 106751986, 104504510, 180557529, 200000000,
         189352348, 174010186, 100000000, 100000000, 152106037, 152106037,
         101569035, 106751986)),
    8: (("111111111100000", "11111111100000", "1111111000000", "111111111111",
         "11111000000", "1111111111", "111000000", "11111111", "1111010",
         "111110", "11110", "1110", "111", "11", "1"),
        (100000000, 100000000, 169759954, 186429795, 196018182, 178094874,
         222683517, 178094874, 103769924, 103769924, 103769924, 103769924,
         103769924, 100000000, 148649901, 148649901)),
}


def example_price(m):
    from .five_sectors import _column

    bits, weights = EXAMPLES[m]
    n = 2*m
    edges = tournament(bits, n)
    require(len(weights) == n and min(weights) > 0, "bad example weights")
    incoming = [[] for _ in range(n)]
    for i, j in edges:
        incoming[j].append((i, i % 2 == 0 and j == i+1))
    prices = []
    for b in range(1, n, 2):
        c = (b+1) % n
        s = list(weights)
        s[b] = s[c] = 0
        prices.append(Q(_column(incoming, s, b)[c], weights[b]+weights[c]))
    return min(prices)


if __name__ == "__main__":
    check_factors()
    for m in ROOTS:
        print(m, upper(m), flush=True)
        if m > 4:
            lower(m)
            print("root", float(Root(m).lo), flush=True)
    for m in EXAMPLES:
        print(m, "lower bound", example_price(m))

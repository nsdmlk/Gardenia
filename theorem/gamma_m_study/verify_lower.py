"""Exact lower bounds: witness tournament + active paths -> weights in Q(root), checked
by the repo's exact Bellman-Ford routine theorem.gamma_exact.lower.

Usage: python3 verify_lower.py witnessM.json "c0,...,cd" lo [repo]
"""
import json, sys
from fractions import Fraction as Q
from pathlib import Path
w = json.load(open(sys.argv[1]))
coeffs = tuple(int(c) for c in sys.argv[2].split(","))
repo = Path(sys.argv[4] if len(sys.argv) > 4 else __import__("os").environ.get("GARDENIA_REPO", "../Gardenia"))
sys.path.insert(0, str(repo))
import theorem.gamma_exact as G
m = w["m"]
G.ROOTS[m] = (coeffs, Q(sys.argv[3]))
G.WITNESSES[m] = (tuple(w["bits"]), w["paths"])
orig = G.Root.__init__
def init(self, mm):
    orig(self, mm)
    self.x = (0, 1) + self.zero[2:]
    for _ in range(1500):   # sharper isolation than the repo's 60 halvings
        mid = (self.lo + self.hi) / 2
        if G.evaluate(self.p, mid) < 0:
            self.lo = mid
        else:
            self.hi = mid
G.Root.__init__ = init
u = G.lower(m)
print(f"m={m}: lower bound root of {coeffs} certified; weights (poly basis):", u)

"""Exact lower bounds: witness tournament + active paths -> weights in Q(root), checked
by the repo's exact Bellman-Ford routine theorem.gamma_exact.lower.

Usage: python3 verify_lower.py witnessM.json "c0,...,cd" lo [repo]
"""
import json, sys
from fractions import Fraction as Q
from pathlib import Path
w = json.load(open(sys.argv[1]))
coeffs = tuple(int(c) for c in sys.argv[2].split(","))
repo = Path(sys.argv[4] if len(sys.argv) > 4 else __import__("os").environ.get("GARDENIA_REPO", Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(repo))
import theorem.gamma_exact as G
m = w.get("m", len(w["bits"])//2 + 1)
G.ROOTS[m] = (coeffs, Q(sys.argv[3]))
G.WITNESSES[m] = (tuple(w["bits"]), w["paths"])
u = G.lower(m)
print(f"m={m}: lower bound root of {coeffs} certified with {len(u)} weights")

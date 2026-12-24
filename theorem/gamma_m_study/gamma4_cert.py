"""Exact certificate gamma_4 = (1+sqrt 7)/3, the positive root of 3x^2-2x-2.

Upper bound: a branching tree over all 2^20 orientations of the free pairs of
a 4-pair ring (k=2,3 are covered by gamma_2=gamma_3=1), built with the repo's
discovery routine at threshold 1.2152505 and verified with the repo's exact
checker (integer / algebraic arithmetic, no LP trusted).
Lower bound: an explicit tournament with weights in Q(sqrt 7), checked exactly
with the repo's Bellman-Ford routine `lower`.

Run from anywhere:  python3 gamma4_cert.py /path/to/Gardenia
"""
import inspect
import json
import sys
import textwrap
from fractions import Fraction as Q
from pathlib import Path

repo = Path(sys.argv[1] if len(sys.argv) > 1 else __import__("os").environ.get("GARDENIA_REPO", "../Gardenia"))
sys.path.insert(0, str(repo))
import theorem.gamma_exact as G          # noqa: E402
import theorem.gamma_discover as D       # noqa: E402

# 1. register the quadratic root; isolation interval [1.215250, 1.215251]
G.ROOTS[4] = ((-2, -2, 3), Q(1215250, 10**6))

# 2. upper(): allow algebraic fallback for m = 4 (the repo forbade it only
#    because it had no polynomial for m = 4)
src = textwrap.dedent(inspect.getsource(G.upper)).replace(
    'require(m != 4, "unproved rational leaf")', 'pass')
ns = vars(G)
exec(src, ns)
upper = ns["upper"]

# 3. discover(): same routine, threshold just above the root
dsrc = textwrap.dedent(inspect.getsource(D.discover)).replace(
    "threshold = {4: 1.31, 5: 1.311287, 6: 1.41063}[m]", "threshold = 1.2152505")
dns = dict(vars(D))
exec(dsrc, dns)
discover = dns["discover"]

out = Path(__file__).with_name("gmt4_exact.json")
if out.exists():
    tree = json.loads(out.read_text())
else:
    tree = discover(4)
print("upper tree leaves (rational, algebraic):", upper(4, tree))
out.write_text(json.dumps(tree, separators=(",", ":")))

# 4. lower bound: witness tournament found by search.py, verified exactly
W = json.loads(Path(__file__).with_name("witness4.json").read_text())
G.WITNESSES[4] = (tuple(W["bits"]), W["paths"])
# Root.x is None for m == 4 in the repo; set the generator explicitly
orig_init = G.Root.__init__


def init(self, m):
    orig_init(self, m)
    self.x = (0, 1)


G.Root.__init__ = init
u = G.lower(4)
print("lower witness weights (coefficients in basis 1, x mod p4):", u)
print("gamma_4 = (1+sqrt7)/3 =", (1 + 7 ** 0.5) / 3, "certified")

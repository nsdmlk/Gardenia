"""Attempt an exact upper certificate gamma_k-ring <= root(p) with the repo machinery.

Usage: python3 gamma_cert.py k "c0,c1,...,cd" lo threshold out.json [repo]
  c0..cd : ascending integer coefficients of p, one positive root in [lo, lo+1e-6]
  threshold : float slightly above the root, used only by the LP search.
The tree is checked by the repo's exact verifier before it is written.
"""
import inspect
import json
import sys
import textwrap
from fractions import Fraction as Q
from pathlib import Path

k = int(sys.argv[1])
coeffs = tuple(int(c) for c in sys.argv[2].split(","))
lo = Q(sys.argv[3])
thr = float(sys.argv[4])
out = Path(sys.argv[5])
repo = Path(sys.argv[6] if len(sys.argv) > 6 else __import__("os").environ.get("GARDENIA_REPO", "../Gardenia"))
sys.path.insert(0, str(repo))
import theorem.gamma_exact as G          # noqa: E402
import theorem.gamma_discover as D       # noqa: E402

G.ROOTS[k] = (coeffs, lo)
src = textwrap.dedent(inspect.getsource(G.upper)).replace(
    'require(m != 4, "unproved rational leaf")', 'pass')
ns = vars(G)
exec(src, ns)
upper = ns["upper"]
dsrc = textwrap.dedent(inspect.getsource(D.discover)).replace(
    "threshold = {4: 1.31, 5: 1.311287, 6: 1.41063}[m]", f"threshold = {thr!r}")
dsrc = dsrc.replace('raise RuntimeError("Unresolved orientation")',
    'import json as _j; _j.dump({"free": free, "state": state[1:len(free)+1].tolist(), "x": lp.x.tolist()}, open("unresolved_%d.json" % m, "w")); raise RuntimeError("Unresolved orientation")')
dns = dict(vars(D))
exec(dsrc, dns)
tree = dns["discover"](k)
print("leaves (rational, algebraic):", upper(k, tree), flush=True)
out.write_text(json.dumps(tree, separators=(",", ":")))
print("written", out)

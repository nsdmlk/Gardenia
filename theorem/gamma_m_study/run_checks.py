"""Re-run every certified claim of GAMMA_M_GENERAL.md from the saved files.

    GARDENIA_REPO=/path/to/Gardenia python3 run_checks.py

Needs only the Python standard library + sympy (for limit_upper) and the repo's
theorem/gamma_exact.py. No LP solver is used. Takes a few minutes (k = 7 tree).
"""
import json
import os
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
env = dict(os.environ)
env.setdefault("GARDENIA_REPO", str(HERE.parents[1]))
PY = sys.executable


def run(*args):
    print("$", " ".join(args), flush=True)
    out = subprocess.run([PY, *args], cwd=HERE, env=env, capture_output=True, text=True)
    text = (out.stdout + out.stderr).strip()
    print("  " + text[:400].replace("\n", "\n  "), flush=True)
    if out.returncode:
        raise SystemExit(f"FAILED: {' '.join(args)}")


def rational_bound(path):
    d = json.loads((HERE / path).read_text())
    m, w, bits = d["m"], d["weights"], d["bits"]
    n = 2 * m
    edges = {(i, j) if b == "1" else (j, i) for i, row in enumerate(bits)
             for j, b in enumerate(row, i + 1)}
    hard = {(i, i + 1) for i in range(0, n, 2)}
    best = None
    for b in range(1, n, 2):
        c = (b + 1) % n
        s = list(w); s[b] = s[c] = 0
        dist = [None] * n; dist[b] = 0
        for _ in range(n):
            for (i, j) in edges:
                if dist[j] is not None:
                    y = dist[j] + (0 if (i, j) in hard else s[i] + s[j])
                    if dist[i] is None or y < dist[i]:
                        dist[i] = y
        p = Q(dist[c], w[b] + w[c])
        best = p if best is None or p < best else best
    assert best == Q(*d["bound"]), "rational bound mismatch"
    print(f"  m={m}: exact rational lower bound {best} = {float(best):.12f}")


if __name__ == "__main__":
    run("gamma4_cert.py")                                                   # gamma_4 both sides
    run("gamma_tree.py", "verify", "4", "-2,-2,3", "1.215250", "tree4.json")
    run("gamma_tree.py", "verify", "5", "-16,-20,-1,9,8", "1.311286", "tree5.json")
    run("gamma_tree.py", "verify", "6", "-32,-76,-45,9,26,18", "1.410629", "tree6.json")
    run("gamma_tree.py", "verify", "7", "-128,-104,100,47,-53,26", "1.432393", "tree7.json")
    run("verify_lower.py", "witness7.json", "-128,-104,100,47,-53,26", "1.432393")
    run("verify_lower.py", "witness8_repo.json", "-12,-8,10,1", "1.432495")
    run("verify_lower.py", "witness8.json", "-48,-172,-204,30,133,10", "1.436176")
    run("verify_lower.py", "witness9.json", "-32,-96,-124,16,90,-1", "1.438279")
    run("verify_lower.py", "witness10.json", "32,60,-8,-37,2", "1.439583")
    review = HERE.parent / "paper2" / "review-for-ilya-2026-12-24" / "verification"
    run("verify_lower.py", str(review / "witness11.json"),
        "288,456,184,539,458,-95,-198,-225,18", "1.439602")
    run(str(review / "standalone.py"))
    run(str(review / "stress.py"))
    print("$ rational bound m=10")
    rational_bound("rational_m10.json")
    run("limit_upper.py", "check")
    print("ALL CHECKS PASSED")

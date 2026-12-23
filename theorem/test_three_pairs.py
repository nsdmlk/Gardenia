"""Cross-check the gap reduction independently of any SMT solver."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

import pytest

from theorem.three_pairs import PATTERNS, WITNESSES, build, satisfies, smt

SOURCE = Path(__file__).parent / "paper2/frontier-audit-2026-12-22/gaps.py"
# Pair endpoints, minimum and first/last threshold labels for each gap.
LAYOUT = {
    "10": ([(0, 1), (3, 4)], {0: (2, 5, 6)}),
    "11": ([(0, 1), (3, 4)], {0: (2,), 1: (5,)}),
    "100": ([(0, 1), (3, 4), (5, 6)], {0: (2, 7, 8)}),
    "110": ([(0, 1), (3, 4), (6, 7)], {0: (2, 8, 9), 1: (5, 10, 11)}),
    "111": ([(0, 1), (3, 4), (6, 7)], {0: (2,), 1: (5,), 2: (8,)}),
}


def ray(row):
    scale = next((abs(c) for c in row if c), 1)
    return tuple(Q(c, scale) for c in row)


def canonical(clauses):
    return {
        (tuple(sorted(lits)), tuple(sorted(map(ray, opts)))) for lits, opts in clauses
    }


@pytest.mark.parametrize("code", PATTERNS)
def test_minima_match_original(code):
    source = run_path(str(SOURCE))["instance"]
    n, pairs, clauses = source(code)
    if code == "10":
        clauses = clauses[:-2]  # §4.2, intentionally replaced by the threshold rule
    system = build(code, False)
    assert system.size == n and list(system.pairs) == pairs
    assert canonical(system.clauses) == canonical(clauses)


@pytest.mark.parametrize("code", WITNESSES)
def test_relaxed_witness(code):
    system = build(code, False)
    weights, bits = WITNESSES[code]
    assert satisfies(system, weights, bits)
    assert not satisfies(system, [1] * system.size, bits)
    assert not satisfies(system, weights, "0" * len(bits))


@pytest.mark.parametrize("code", PATTERNS)
def test_all_forms_from_rational_transfers(code):
    """Derive every coefficient by evaluating the abstract inequalities on a basis."""
    system = build(code, "0" in code)
    hard, gaps = LAYOUT[code]
    n = 2 * len(hard) + sum(map(len, gaps.values()))
    assert n == system.size
    assert system.pairs == tuple(e for e in combinations(range(n), 2) if e not in hard)
    h = (Q("3.4179") - 1) / 2
    k = Q("3.4179") / 2
    axes = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    reference, bounds = [], []

    def record(arcs, values):
        literals = set()
        for a, b in arcs:
            if (b, a) in hard:
                return
            if a != b and (a, b) not in hard:
                j = system.pairs.index(tuple(sorted((a, b)))) + 1
                literals.add(j if b < a else -j)
        if any(-x in literals for x in literals):
            return
        forms = list(zip(*(values(u) for u in axes)))
        reference.append((literals, [forms[0]] + [r for r in forms[1:] if max(r) > 0]))

    for i, (a, b) in enumerate(hard):
        c, d = hard[(i + 1) % len(hard)]
        if i in gaps:
            p, *ends = gaps[i]
            for z in ends:
                bounds.extend(
                    [
                        ray([u[z] - u[p] for u in axes]),
                        ray([h * u[p] - u[z] for u in axes]),
                    ]
                )
            links = [edge for z in gaps[i] for edge in ((a, z), (b, z), (z, c), (z, d))]
        else:
            links = list(product((a, b), (c, d)))
        for v, w in links:
            entering = v in (a, b)
            inside = i in gaps
            selected = w if entering else v
            near = (
                inside and bool(ends) and selected == (ends[0] if entering else ends[1])
            )
            for anchor in [None, *hard, *((j, j) for j in range(n))]:
                if anchor is None:
                    if inside and not near:
                        continue
                    arcs = [(w, v)]
                else:
                    t, s = anchor
                    arcs = [(s, v), (w, t)]

                def values(u):
                    left = h * u[b] if v == b else k * u[b] - u[a]
                    right = h * u[c] if w == c else k * u[c] - u[d]
                    budget = 0 if anchor is None else u[t] + u[s]
                    if not inside:
                        return (budget - left - right,)
                    j = (
                        (v if entering else w)
                        if anchor is None
                        else (t if entering else s)
                    )
                    initial = h * (u[selected] if near else u[p])
                    follow = h * (h * u[p] + u[selected]) if near else 2 * h * u[p]
                    return budget - (left if entering else right) - initial, 2 * u[
                        j
                    ] - follow

                record(arcs, values)
    assert canonical(reference) == canonical(system.clauses)
    assert sorted(bounds) == sorted(map(ray, system.bounds))
    assert smt(system).count("(assert ") == n + len(bounds) + len(system.clauses)

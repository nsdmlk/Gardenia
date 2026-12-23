"""Three mandatory pairs at R=2. See paper2/THREE_PAIRS.md for the reduction.

The generator uses integers only. The optional solvers read the same QF_LRA
formula. A feasible relaxation need not describe a real cycle.
"""

import argparse
from dataclasses import dataclass
from itertools import combinations, product
from math import gcd
from pathlib import Path

H, K, D = 24179, 34179, 20000  # h=H/D, k=K/D
PATTERNS = ("10", "11", "100", "110", "111")
# Weights and lexicographic orientations for the minimum-only relaxation.
WITNESSES = {
    "100": ((11, 10, 8, 10, 11, 10, 10), "000001000010101111"),
    "110": ((18, 17, 14, 14, 14, 14, 17, 18), "0000001111001111011011010"),
}


@dataclass(frozen=True)
class System:
    size: int
    pairs: tuple
    # Disjunction of signed Boolean variables and strict forms (dot u > 0).
    clauses: tuple
    # Additional non-strict forms (dot u >= 0).
    bounds: tuple


def build(pattern, markers=True):
    """Keep the minimum p and optionally the first/last rows of weight <= hp."""
    if pattern not in PATTERNS:
        raise ValueError(f"expected one of {PATTERNS}")
    hard, gaps = [], {}
    n = 0
    for i, bit in enumerate(pattern):
        hard.append((n, n + 1))
        n += 2
        if bit == "1":
            gaps[i] = n
            n += 1
    marks = {}
    if markers:
        for i in gaps:
            marks[i] = (n, n + 1)
            n += 2
    pairs = tuple(e for e in combinations(range(n), 2) if e not in hard)
    index = {e: j for j, e in enumerate(pairs, 1)}
    clauses, bounds = [], []
    anchors = [(i, i) for i in range(n)] + hard

    def form(*terms):
        coeff = [0] * n
        for i, c in terms:
            coeff[i] += c
        factor = gcd(*coeff) or 1
        return tuple(c // factor for c in coeff)

    def require(edges, *options):
        # If both chosen orientations hold, at least one strict form must hold.
        literals = set()
        for i, j in edges:
            if i == j or (i, j) in hard:
                continue
            if (j, i) in hard:
                return
            lit = -index[i, j] if i < j else index[j, i]
            if -lit in literals:
                return
            literals.add(lit)
        clauses.append((tuple(sorted(literals)), tuple(options)))

    def cost(endpoint, chosen):
        # D times F or G. The argument endpoint is the row on the numerical arc.
        if endpoint == chosen:
            return [(chosen, H)]
        return [(endpoint, K), (chosen, -D)]

    def transfer(v, w, costs, stop=None, direct=False, reverse=False):
        # v to w in cyclic order. The station t=>s may be a single row.
        negative = [(i, -c) for i, c in costs]
        if direct:
            options = [form(*negative)]
            if stop is not None:
                options.append(stop(w if reverse else v))
            require([(w, v)], *options)
        for t, s in anchors:
            options = [form(*negative, (t, D), (s, D))]
            if stop is not None:
                extra = stop(s if reverse else t)
                if max(extra) > 0:
                    options.append(extra)
            require([(s, v), (w, t)], *options)

    for i, left in enumerate(hard):
        right = hard[(i + 1) % len(hard)]
        if i not in gaps:
            for v, w in product(left, right):
                transfer(v, w, cost(left[1], v) + cost(right[0], w), direct=True)
            continue
        p = gaps[i]
        for z in marks.get(i, ()):
            bounds.extend([form((z, 1), (p, -1)), form((p, H), (z, -D))])
        # The right half is the left half in the reversed order. Its station
        # changes in the opposite direction, hence the s in the last term.
        for side, pair in enumerate((left, right)):
            for z in (p, *marks.get(i, ())):
                near = i in marks and z == marks[i][side]
                lo = z if near else p

                def stop(j):
                    if near:
                        # 2 u_j > h (hp + u_z)
                        return form((j, 2 * D * D), (p, -H * H), (z, -H * D))
                    return form((j, D), (p, -H))

                for v in pair:
                    costs = cost(pair[1 - side], v) + [(lo, H)]
                    start, end = (v, z) if side == 0 else (z, v)
                    transfer(start, end, costs, stop, direct=near, reverse=bool(side))
    return System(n, pairs, tuple(clauses), tuple(bounds))


def satisfies(system, weights, bits):
    """Check a proposed integer witness independently of either solver."""
    if len(weights) != system.size or min(weights) <= 0:
        return False
    if len(bits) != len(system.pairs) or set(bits) - {"0", "1"}:
        return False

    def value(row):
        return sum(x * y for x, y in zip(row, weights, strict=True))

    return all(value(row) >= 0 for row in system.bounds) and all(
        any((bits[abs(j) - 1] == "1") == (j > 0) for j in literals)
        or any(value(row) > 0 for row in alternatives)
        for literals, alternatives in system.clauses
    )


def smt(system):
    """Emit solver-neutral SMT-LIB. Homogeneity allows min(u) >= 1."""

    def summation(row, sign):
        terms = [f"(* {sign*c} u{i})" for i, c in enumerate(row) if sign * c > 0]
        if len(terms) < 2:
            return terms[0] if terms else "0"
        return "(+ " + " ".join(terms) + ")"

    def linear(row, op):
        return f"({op} {summation(row, 1)} {summation(row, -1)})"

    lines = ["(set-logic QF_LRA)"]
    for i in range(system.size):
        lines.extend([f"(declare-const u{i} Real)", f"(assert (>= u{i} 1))"])
    for j in range(1, len(system.pairs) + 1):
        lines.append(f"(declare-const b{j} Bool)")
    for row in system.bounds:
        lines.append(f"(assert {linear(row, '>=')})")
    for lits, forms in system.clauses:
        terms = [f"b{j}" if j > 0 else f"(not b{-j})" for j in lits]
        terms.extend(linear(row, ">") for row in forms)
        expr = "(or " + " ".join(terms) + ")" if len(terms) > 1 else terms[0]
        lines.append(f"(assert {expr})")
    return "\n".join(lines) + "\n"


def check(text, engine):
    if engine == "z3":
        import z3

        solver = z3.SolverFor("QF_LRA")
        solver.from_string(text)
        return str(solver.check())
    import cvc5

    tm = cvc5.TermManager()
    solver = cvc5.Solver(tm)
    solver.setOption("produce-proofs", "true")
    solver.setOption("check-proofs", "true")
    parser = cvc5.InputParser(solver)
    parser.setStringInput(cvc5.InputLanguage.SMT_LIB_2_6, text, "three_pairs")
    while True:
        cmd = parser.nextCommand()
        if cmd.isNull():
            break
        message = cmd.invoke(solver, parser.getSymbolManager())
        if message.strip():
            raise RuntimeError(message)
    result = solver.checkSat()
    if result.isUnsat() and not solver.getProof():
        raise RuntimeError("missing cvc5 proof")
    return str(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", choices=("z3", "cvc5"))
    parser.add_argument("--export", type=Path)
    parser.add_argument("--pattern", choices=PATTERNS)
    args = parser.parse_args()
    if not args.engine and not args.export:
        parser.error("specify --engine or --export")
    if args.export:
        args.export.mkdir(exist_ok=True, parents=True)
    for code in [args.pattern] if args.pattern else PATTERNS:
        if code in WITNESSES and not satisfies(build(code, False), *WITNESSES[code]):
            raise RuntimeError("invalid minimum-only witness")
        system = build(code, markers="0" in code)
        text = smt(system)
        if args.export:
            (args.export / f"{code}.smt2").write_text(text + "(check-sat)\n")
        print(code, system.size, "weights,", len(system.clauses), "clauses", flush=True)
        if args.engine:
            result = check(text, args.engine)
            print(args.engine, result, flush=True)
            if result != "unsat":
                raise RuntimeError(f"{code}: no exclusion established")


if __name__ == "__main__":
    main()

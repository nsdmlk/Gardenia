# Progress log — general formula for γ_m

Repo: github.com/nsdmlk/Gardenia (cloned 23 Dec 2026, depth 1). Folders studied: `theorem/`, `theorem/paper2/`, `ideas/`.

## Status

- [x] Read: `paper2/JOINT_LIMIT.md`, `GAMMA_M.md`, `GAMMA_SECTORS.md`, `GAMMA_EXACT.md`, `FIVE_SECTORS.md`,
      `FINITE_BOUND.md`, `ideas/Gardenia_Extremal_Function_G_RU.md`, code `gamma_exact.py`, `gamma_discover.py`,
      `gamma_m.py`, `finite_bound.py`.
- [x] Independent LP evaluator of g_T for one tournament (`gamma_lp.py`); reproduces γ_5, γ_6 witnesses and the
      repo's m = 7, 8 examples.
- [x] Tournament search: hill climbing (`search.py`), pair insertion (`extend.py`), annealing (`anneal.py`).
- [x] Exact algebraic value from a numerical optimum: active paths → Gauss–Newton (80 digits) → gcd of
      interpolated minors → irreducible factor (`exact_poly.py`). Reproduces p_5 and p_6 exactly.
- [x] **γ_4 = (1+√7)/3**: search found it, `gamma4_cert.py` certifies upper (repo checker, 61+7 leaves)
      and lower (exact witness).
- [x] **Closed-form upper bound Γ_m for all m** (R→∞ limit of FINITE_BOUND recursion), proof in
      GAMMA_M_GENERAL.md §4, exact check m = 4…40 (`limit_upper.py check`).
- [x] Exact algebraic forms of the repo's m = 7, 8 examples (quintic and cubic) and exact certification.
- [x] **New lower bounds** γ_8 ≥ 1.436176330, γ_9 ≥ 1.438279396, γ_10 ≥ 1.439583048, γ_11 ≥ 1.439602063.
      The 24 December review gives exact optima for these four fixed orientations. Global optimality stays open.
- [x] Repo's short-path tree method fails for k = 7 (a three-paid-arc path violates a threshold passed by all shorter paths at the recorded weights).
- [x] General-path certificate tree `gamma_tree.py`: re-certifies k = 4, 5, 6 independently.
- [x] **γ_7 upper certificate**: 9 924 leaves (9 922 rational, 2 algebraic), exact check passed → γ_7 = root of q_7 certified.
- [ ] k = 8 upper certificate (104 free pairs; needs faster implementation).
- [ ] Close the gap Γ_m vs γ_m (≈ 0.3).

## Timeline (what was tried and what happened)

1. LP model checked against the repo witnesses: 1.31128687, 1.41062967, 1.43239354, 1.43249505. OK.
2. Random hill climbing: m = 4 → 1.2152504 (5 of 10 restarts), identified as root of 3x²−2x−2;
   m = 5 → γ_5 in 4 of 6 restarts; m ≥ 6 random restarts get stuck (best 1.3498 for m = 6).
3. Pair insertion from the best (m−1)-ring works well: m=8 1.436176, m=9 1.438279, m=10 1.439583, m=11 1.439602.
   Annealing (15 min each) did not improve the repo's m = 7, 8 tournaments.
4. Repo discovery with threshold 1.4323936 for k = 7: "Unresolved orientation" — the ≤2-paid-arc relaxation is too weak.
5. New tree search with lazy long paths: k = 4 (92 leaves, 1 s), k = 5 (404, 9 s), k = 6 (1 636, 70 s), k = 7 (9 924 leaves,
   ~9 min). First k = 7 attempt failed exact verification on one leaf (dual support chosen at threshold, not at root);
   fixed by exact checking during search + dual retry at the root + further splitting.
6. Found the closed form for Γ_m by identifying Γ_5…Γ_10 (x²−x−1, 2x²−x−4, 2x³−x²−3x−2, …), then proved it.

## Numbers to reproduce (see README.md for commands)

| quantity | value |
|---|---|
| γ_4 | (1+√7)/3 = 1.2152504370215302 |
| γ_7 (exact, certified) | root of 26x⁵−53x⁴+47x³+100x²−104x−128 = 1.4323935340134238 |
| γ_8 (lower, exact) | root of 10x⁵+133x⁴+30x³−204x²−172x−48 = 1.4361763301731203 |
| γ_9 (lower, exact) | root of x⁵−90x⁴−16x³+124x²+96x+32 = 1.4382793961927236 |
| γ_10 (lower, rational) | 306430189/212860378 = 1.4395830350 |
| Γ_7, Γ_8 | 1.7148059167, 1.7377537042 |

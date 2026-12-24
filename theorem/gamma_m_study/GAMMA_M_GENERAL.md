# γ_m: is there a general formula? — study of `theorem/` and `ideas/`

Working report, 23 December 2026. Builds on `theorem/paper2/JOINT_LIMIT.md`, `GAMMA_M.md`,
`GAMMA_SECTORS.md`, `GAMMA_EXACT.md`, `FINITE_BOUND.md` and `ideas/Gardenia_Extremal_Function_G_RU.md`.
Everything marked **certified** is checked in exact integer / algebraic arithmetic with the
repo's own verifier code (`theorem/gamma_exact.py`: `dependence`, `Root`, `lower`).
Everything marked **numerical** comes from LP search and is not a proof.

## 0. Short answer

1. **A closed formula in radicals for every γ_m does not exist.** This is already proved in the repo
   (`GAMMA_EXACT.md` §5: γ_6 is a root of an irreducible quintic with Galois group S₅).
   The new data below (minimal polynomials for m = 4…10) show no recursion or pattern either:
   degrees 2, 4, 5, 5, 5, 5, 4 and unrelated coefficients.
2. **The general exact formula is the finite algebraic one** (`GAMMA_M.md`, eq. (2)):
   γ_m = max over rings with k ≤ m blocks of the threshold g_S, and g_S is the smallest x in a
   finite set of polynomial roots where a determinant-sign test Q_S(x) switches on. It is exact
   for every m, but it is an algorithm, not a closed form.
3. **New: an explicit closed-form upper bound for every m** (section 4, with proof):

   $$\gamma_m\le\Gamma_m,\qquad
   \Gamma_m=\text{largest root of}\;
   \begin{cases}x^{(m-4)/2}(2x^2-3x-1)=2(x-2), & m\text{ even},\\[2pt]
   x^{(m-3)/2}(2x^2-3x-1)=(x-2)(x+1), & m\text{ odd}.\end{cases}$$

   Γ_4 = 3/2, Γ_5 = φ = (1+√5)/2, Γ_6 = (1+√33)/4, Γ_m ↑ (3+√17)/4. This is the R→∞ limit of
   the repo's `FINITE_BOUND` recursion solved in closed form. It is valid but weak: Γ_m − γ_m ≈ 0.3.
4. **New exact values and bounds:** γ_4 = (1+√7)/3 (certified, upper and lower);
   γ_5, γ_6 re-certified by an independent tree; **γ_7 = root of 26x⁵−53x⁴+47x³+100x²−104x−128 = 1.4323935340… (certified, Galois group S₅)**;
   improved certified lower bounds γ_8 ≥ 1.436176, γ_9 ≥ 1.438279, γ_10 ≥ 1.439583, γ_11 ≥ 1.439602 (numerical).
   The m = 8 ring already beats the five-sector family at 45 blocks.

So the honest "general formula" is a sandwich:  **L_m ≤ γ_m ≤ Γ_m**, with exact values now known for m ≤ 7.

## 1. Setting (one paragraph)

C_m(R) = sup E/P over tables with min(width, columns) ≤ m and ratio of scales ≤ R; γ_m = lim C_m(R)/R
(`JOINT_LIMIT.md`, with 0 ≤ C_m(R)/R − γ_m ≤ 1/R). By the ring reduction, γ_m = max over rings of k ≤ m
mandatory pairs (2k vertices, arcs 2i ⇒ 2i+1 free, designated arcs b = 2i+1 → c = b+1) and over all
tournaments T on top of the ring of

$$g_T=\sup_{u>0}\ \min_{b}\ \frac{\operatorname{dist}_b(c,b)}{u_b+u_c},$$

where in column b the scales are s_b = s_c = 0, s_i = u_i, and a non-mandatory arc i→j costs s_i+s_j.

## 2. Table of values

| m | γ_m | minimal polynomial of the value | status |
|---:|---|---|---|
| 2, 3 | 1 | x − 1 | proved in repo (`FRONTIER.md`) |
| 4 | **(1+√7)/3 = 1.215250437021…** | 3x² − 2x − 2 | **new, certified** (tree 68 leaves + witness) |
| 5 | 1.311286871226… | 8x⁴+9x³−x²−20x−16 | repo; re-certified with general-path tree |
| 6 | 1.410629670594… | 18x⁵+26x⁴+9x³−45x²−76x−32 | repo; re-certified with general-path tree |
| 7 | **1.432393534013…** | 26x⁵−53x⁴+47x³+100x²−104x−128 | **new, certified** (tree 9 924 leaves + exact witness); Galois S₅ |
| 8 | ≥ 1.436176330173… | 10x⁵+133x⁴+30x³−204x²−172x−48 | **new lower bound, certified** (repo had 1.432495) |
| 9 | ≥ 1.438279396193… | x⁵−90x⁴−16x³+124x²+96x+32 | **new lower bound, certified** |
| 10 | ≥ 1.439583048603… | 2x⁴−37x³−8x²+60x+32 (numerical) | certified rational bound 306430189/212860378 = 1.4395830350 |
| 11 | ≥ 1.4396021 | — | numerical only |
| ∞ | γ = sup γ_m ∈ [1.443000, 1.780776] | (3+√73)/8 ≤ γ ≤ (3+√17)/4 | repo |

Increments: γ_5−γ_4 = 0.096, γ_6−γ_5 = 0.099, γ_7−γ_6 = 0.022, then ≥ 0.0038, 0.0021, 0.0013, 0.00002.
The lower bounds for m ≥ 8 were all found by **inserting one mandatory pair** into the best (m−1)-ring and
re-optimising the tournament (`extend.py`). For comparison, five sectors give λ_8 = 1.43597 only with 45 blocks.

Upper bounds valid for every m: γ_m ≤ min(Γ_m, (3+√17)/4); e.g. Γ_7 = 1.7148, Γ_8 = 1.7378, Γ_10 = 1.7591.

## 3. Certificates (what exactly was checked)

**Upper bounds.** A branching tree over all 2^F orientations of the F free pairs of a k-pair ring; each leaf
lists strict necessary inequalities (u_i > 0, u_i − u_0 > 0, and one inequality per back path built from
fixed arcs) and a non-negative linear dependence proves they cannot hold together at t = root. The repo's
verifier only accepts paths with ≤ 2 paid arcs; for k = 7 that relaxation is too weak (an orientation with
true value 1.4305 survives it, `unresolved_7.json`). `gamma_tree.py` allows simple paths of any length,
generates them lazily, and checks every leaf with the repo's exact `dependence` (rational point first,
algebraic root second).

| k | free pairs | leaves | result |
|---:|---:|---:|---|
| 4 | 20 | 68 (repo checker) / 92 (general) | ring value ≤ (1+√7)/3 |
| 5 | 35 | 404 | ≤ root of p_5 (agrees with repo) |
| 6 | 54 | 1 636 | ≤ root of p_6 (agrees with repo) |
| 7 | 77 | 9 924 (9 922 rational + 2 algebraic) | **ring value ≤ root of q_7 — new** |

**Lower bounds.** A tournament plus a set of active paths; the weights are the positive kernel vector of the
path equations in Q(root), and the repo's `lower` routine re-runs Bellman–Ford in exact algebraic arithmetic
for every column (`verify_lower.py`). For m = 10 the exact kernel check failed (degenerate face), so a
rational bound from rounded LP weights is certified instead (`verify_rational.py`).

γ_4 witness: weights (2, √7−1, √7−1, 2, 1, 1, 1, 1) on the tournament in `witness4.json`.

## 4. Theorem: closed form of the R → ∞ finite-size bound

`FINITE_BOUND.md` gives C_m(R) ≤ U_m(R), where U_m(R) is the least T passing the test
β_0 = h, β_{s+1} = min{h, max(k − (3−β_s)/k, k² − 1 − k(2−β_s))}, β_s + h ≥ 2 (0 ≤ s ≤ m−3),
with h = (T−1)/R, k = T/R, T ≥ (3R+1)/2.

**Limit test.** Put T = τR and let R → ∞: h, k → τ. Write e_s = τ − β_s and
κ = 1 + 3τ − 2τ² (> 0 for τ < (3+√17)/4). The two branches become two increasing affine maps

$$f_B(e)=\tau e+\kappa,\qquad f_A(e)=\frac{e+3-\tau}{\tau},\qquad e_{s+1}=\min\{f_A(e_s),f_B(e_s)\},\ e_0=0,$$

and the test is e_{m−3} ≤ 2τ − 2 (the cap β ≤ τ is e ≥ 0, never active; e_s increases, so only the last
step matters).

**Step 1 (min over words).** Both maps increase, so by induction e_N = min over all words w ∈ {A,B}^N of w(0).

**Step 2 (order).** f_A∘f_B(e) = e + (κ+3−τ)/τ < e + κ + 3 − τ = f_B∘f_A(e) because κ + 3 − τ = 2(2+τ−τ²) > 0 for
τ < 2. Applying B before A is always better, so the optimal word is B^p A^q, p + q = N = m − 3.

**Step 3 (closed form).** f_B^p(0) = κ(τ^p − 1)/(τ − 1). The condition f_A^q(e) ≤ 2τ − 2 is
e ≤ g^q(2τ−2) with g(e) = τe + τ − 3, whose fixed point is (3−τ)/(τ−1). Equating gives

$$\kappa\,(\tau^p+\tau^q-1)\le 3-\tau .$$

For fixed p + q the left side is smallest at the balanced split p = ⌈N/2⌉, q = ⌊N/2⌋ (convexity of τ^s).
With c = 2τ² − 3τ − 1 = −κ the boundary equation becomes exactly the two cases in §0:
m even: τ^{(m−4)/2} c = 2(τ − 2); m odd: τ^{(m−3)/2} c = (τ − 2)(τ + 1).

**Step 4 (passage to γ_m).** For τ > Γ_m the limit inequalities hold strictly (both maps increase in τ), so they
survive for all large R with h = τ − 1/R, k = τ; hence U_m(R) ≤ τR and γ_m = lim C_m(R)/R ≤ τ. ∎

Exact check: `limit_upper.py check` verifies with rational arithmetic, for m = 4…40, that the recursion fails just
below and passes just above the largest root of the closed-form polynomial. Γ_m → (3+√17)/4 = C_0(R)/R limit,
consistent with `DAG_BOUND.md`.

| m | 4 | 5 | 6 | 7 | 8 | 10 | 16 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Γ_m | 1.5 | 1.618034 | 1.686141 | 1.714806 | 1.737754 | 1.759078 | 1.777345 | 1.780743 |

## 5. Why there is no nicer pattern (observations)

- q_7, q_8, q_9 also have Galois group S₅ (mod-p factorisation types include a 5-cycle and a transposition,
  Dedekind's theorem), so γ_7 is a second, independent instance where radicals are impossible.
- Minimal polynomials (table §2) have degrees 2, 4, 5, 5, 5, 5, (4) — far below the bound deg ≤ m and not monotone;
  leading coefficients 3, 8, 18, 26, 10, 1, 2; discriminants have unrelated large prime factors
  (e.g. p_5: 2⁴·5²·517243, p_6: 2⁷·5²·179·6029209). No linear recurrence p_{m+1} = (ax+b)p_m + c p_{m−1} fits.
- The extremal tournament changes combinatorially from m to m+1 (the m = 5, 6 witnesses are different graphs;
  from m = 7 on, the best found rings are "previous ring + one inserted pair"). A formula valid for all m would
  have to describe the optimal tournament for all m, which is exactly what is unknown.
- Lower and upper envelopes do have closed forms: five sectors (`GAMMA_SECTORS.md`, eq. (1)) and Γ_m (§4).

## 6. Open problems and next steps

1. Close the gap between Γ_m and γ_m: a stronger necessary condition than the β-recursion (e.g. using paths with
   three paid arcs) would give a sharper closed-form upper envelope.
2. Upper certificates for k = 8 (104 free pairs) need a faster tree search (C or better branching).
3. Does the pair-insertion sequence exceed α = (3+√73)/8 = 1.443000? Numerically it is at 1.43960 for m = 11 and
   slowing down; if it stays below α, five sectors remain the best asymptotic family.
4. Is γ_m strictly increasing? Certified: γ_3 < γ_4 < γ_5 < γ_6 < γ_7 < γ_8 (γ_8 ≥ 1.436176 > γ_7).

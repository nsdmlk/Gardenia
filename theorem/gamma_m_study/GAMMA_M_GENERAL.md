# γ_m: is there a general formula? — study of `theorem/` and `ideas/`

Revised 26 December 2026 after [the independent review](../paper2/review-for-ilya-2026-12-24/verification/REPORT_RU.md).
The [ring reduction](../paper2/JOINT_LIMIT.md) gives the admissible matrices.
For a fixed tournament the inner optimization is the reciprocal Collatz–Wielandt
quotient $g_S=1/\rho(B,A)$ in [Friedland (2020), eq. (7)](https://arxiv.org/pdf/1710.07402#page=2).
The extremum over the structured family and its constants are the focus here.
Exact checks combine the general-path trees and independent two-sided certificates.

## 0. Short answer

1. **A closed formula in radicals for every γ_m does not exist.** This is already proved in the repo
   (`GAMMA_EXACT.md` §5: γ_6 is a root of an irreducible quintic with Galois group S₅).
   This leaves open recurrences and representations using other functions.
2. **The general exact formula is the finite algebraic one** (`GAMMA_M.md`, eq. (2)):
   γ_m = max over rings with k ≤ m blocks of the threshold g_S, and g_S is the smallest x in a
   finite set of polynomial roots where a determinant-sign test Q_S(x) switches on. It is exact
   for every m, but it is an algorithm, not a closed form.
3. **New: an explicit closed-form upper bound for m ≥ 4** (section 4, with proof):

   $$\gamma_m\le\Gamma_m,\qquad
   \Gamma_m=\text{largest root of}\;
   \begin{cases}x^{(m-4)/2}(2x^2-3x-1)=2(x-2), & m\text{ even},\\[2pt]
   x^{(m-3)/2}(2x^2-3x-1)=(x-2)(x+1), & m\text{ odd}.\end{cases}$$

   Γ_4 = 3/2, Γ_5 = φ = (1+√5)/2, Γ_6 = (1+√33)/4, Γ_m ↑ (3+√17)/4. This is the R→∞ limit of
   the repo's `FINITE_BOUND` recursion solved in closed form. For example Γ_7 − γ_7 ≈ 0.2824.
4. **New exact values and bounds:** γ_4 = (1+√7)/3 (certified, upper and lower);
   γ_5, γ_6 re-certified by an independent tree; **γ_7 = root of 26x⁵−53x⁴+47x³+100x²−104x−128 = 1.4323935340… (certified, Galois group S₅)**;
   improved certified lower bounds γ_8 ≥ 1.436176, γ_9 ≥ 1.438279, γ_10 ≥ 1.439583, γ_11 ≥ 1.439602 (certified).
   The m = 8 ring already beats the five-sector family at 45 blocks.

So the honest "general formula" is a sandwich:  **L_m ≤ γ_m ≤ Γ_m**, with exact values now known for m ≤ 7.

## 1. Setting (one paragraph)

C_m(R) = sup E/P over tables with min(width, columns) ≤ m and scales satisfying u_i v_j ≤ s_ij ≤ R u_i v_j; γ_m = lim C_m(R)/R
(`JOINT_LIMIT.md`, with 0 ≤ C_m(R)/R − γ_m ≤ 1/R). By the ring reduction, γ_m = max over rings of k ≤ m
mandatory pairs (2k vertices, arcs 2i ⇒ 2i+1 free, designated arcs b = 2i+1 → c = b+1) and over all
tournaments T on top of the ring of

$$g_T=\sup_{u>0}\ \min_{b}\ \frac{\operatorname{dist}_b(c,b)}{u_b+u_c},$$

where in column b the scales are s_b = s_c = 0, s_i = u_i, and a non-mandatory arc i→j costs s_i+s_j.

## 2. Table of values

Each $t_m$ is the unique root of the displayed polynomial in $(a/10^6,(a+1)/10^6)$.
The decimals approximate these roots. For $m=8,9,10,11$ the equality $g_{S_m}=t_m$
holds for the selected tournament and gives $\gamma_m\ge t_m$.

| m | a | Approximate root | Polynomial | Scope |
|---:|---:|---:|---|---|
| 2, 3 | — | 1 (exact) | x − 1 | Global |
| 4 | 1215250 | 1.215250437022 | 3x²−2x−2 | Global |
| 5 | 1311286 | 1.311286871227 | 8x⁴+9x³−x²−20x−16 | Global |
| 6 | 1410629 | 1.410629670594 | 18x⁵+26x⁴+9x³−45x²−76x−32 | Global |
| 7 | 1432393 | 1.432393534013 | 26x⁵−53x⁴+47x³+100x²−104x−128 | Global |
| 8 | 1436176 | 1.436176330173 | 10x⁵+133x⁴+30x³−204x²−172x−48 | Fixed orientation |
| 9 | 1438279 | 1.438279396193 | x⁵−90x⁴−16x³+124x²+96x+32 | Fixed orientation |
| 10 | 1439583 | 1.439583048603 | 2x⁴−37x³−8x²+60x+32 | Fixed orientation |
| 11 | 1439602 | 1.439602063030 | 18x⁸−225x⁷−198x⁶−95x⁵+458x⁴+539x³+184x²+456x+288 | Fixed orientation |

The interval matters especially at 9–11, where there are two positive roots.
The global limit lies in $[(3+\sqrt{73})/8,(3+\sqrt{17})/4]\subset[1.443000,1.780777]$.
We have $\gamma_8-\gamma_7\ge t_8-t_7>0.00378279$.
For later steps only nonnegativity follows. Differences of successive examples
describe achieved values and cannot establish strict growth of the optima.
The lower bounds for m ≥ 8 were all found by **inserting one mandatory pair** into the best (m−1)-ring and
re-optimising the tournament (`extend.py`). For comparison, five sectors give λ_8 = 1.43597 only with 45 blocks.

Upper bounds for m ≥ 4: γ_m ≤ min(Γ_m, (3+√17)/4); e.g. Γ_7 = 1.7148, Γ_8 = 1.7378, Γ_10 = 1.7591.

## 3. Certificates (what exactly was checked)

**Upper bounds.** A branching tree over all 2^F orientations of the F free pairs of a k-pair ring; each leaf
lists strict necessary inequalities (u_i > 0, u_i − u_0 > 0, and one inequality per back path built from
fixed arcs) and a non-negative linear dependence proves they cannot hold together at t = root. The repo's
verifier only accepts paths with ≤ 2 paid arcs; for k = 7 that relaxation is too weak (at the weights in
`unresolved_7.json`, two paid arcs give a minimum above 1.435, yet the path 6→10→0→5 costs below 1.410). `gamma_tree.py` allows simple paths of any length,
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
for every column (`verify_lower.py`). For m = 10 the old rejection came from a negative
pseudo-division multiplier. The chosen 19 equations have rank 19. Normalizing
the leading sign and isolating the root independently of crossing direction
resolves the failure. For 4–11 the [fixed-tournament certificates](../paper2/review-for-ilya-2026-12-24/verification/)
also give positive combinations of return paths proving the reverse inequality
for every choice of weights on those arcs.

γ_4 witness: weights (2, √7−1, √7−1, 2, 1, 1, 1, 1) on the tournament in `witness4.json`.

## 4. Theorem: finite-size bound for m ≥ 4 as R → ∞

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

**Step 4 (passage to the limit).** Write $t_0=(3+\sqrt{17})/4$.
At $3/2$ the test is tight for $m=4$ and fails for larger sizes. At $t_0$
it passes strictly. Let $s$ be the first passing point in this interval.
For $s\le t<t_0$ and $0\le e\le 2s-2$,
$$
\partial_t f_A=-(e+3)/t^2<0,\qquad
\partial_t f_B=e+3-4t\le1-2s<0.
$$
Both maps increase in $e$. Induction gives $0\le e_j(t)\le e_j(s)\le2s-2<2t-2$
for $s<t<t_0$ and $j\le m-3$. The balanced boundary is therefore unique here.
Writing $P_m$ for the polynomial in §0 (left minus right), the signed test
residual in Step 3 equals $-(t+1)P_m$ for even $m$ and $-2P_m$ for odd $m$.
Above $t_0$ through 2, $P_m>0$. For $t\ge2$, $2t^2-3t-1$ exceeds both
$2(t-2)$ and $(t-2)(t+1)$. Thus $s=\Gamma_m$ is the largest real root.
For each fixed $t\in(s,t_0)$ the strict margins persist for sufficiently
large $R$ by continuity with $h=t-1/R$ and $k=t$. Then $tR\ge(3R+1)/2$,
so $C_m(R)\le tR$. Letting $t\downarrow s$ proves the claim.
For $m=2,3$ use $\gamma_m=1$ separately.

Exact check: `limit_upper.py check` verifies with rational arithmetic, for m = 4…40, that the recursion fails just
below and passes just above the largest root of the closed-form polynomial. Γ_m → (3+√17)/4 = C_0(R)/R limit,
consistent with `DAG_BOUND.md`.

| m | 4 | 5 | 6 | 7 | 8 | 10 | 16 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Γ_m | 1.5 | 1.618034 | 1.686141 | 1.714806 | 1.737754 | 1.759078 | 1.777345 | 1.780743 |

## 5. Scope of the algebraic obstruction

The Galois groups for the global values at 6 and 7 are S₅. At 8 and 9 this
statement is about the selected examples only. See the modular factorizations
in §2.5 of the review. These observations give no impossibility theorem for
recurrences, and an exact formula need not identify a maximizing tournament.

## 6. Open problems and next steps

1. Close the gap between Γ_m and γ_m: a stronger necessary condition than the β-recursion (e.g. using paths with
   three paid arcs) would give a sharper closed-form upper envelope.
2. Upper certificates for k = 8 (104 free pairs) need a faster tree search (C or better branching).
3. Does the pair-insertion sequence exceed α = (3+√73)/8 = 1.443000468…? Numerically it is at 1.43960 for m = 11 and
   slowing down; if it stays below α, five sectors remain the best asymptotic family.
4. Is γ_m strictly increasing? Certified: γ_3 < γ_4 < γ_5 < γ_6 < γ_7 < γ_8 (γ_8 ≥ 1.436176 > γ_7).

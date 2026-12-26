# γ_m study — package contents

Study of `theorem/` and `ideas/` of Gardenia: is there a general formula for γ_m = lim_R C_m(R)/R?

**Read first:** `GAMMA_M_GENERAL.md` (results, proofs, table). Work log: `PROGRESS.md`.

## Main results

| | result | status |
|---|---|---|
| general closed form in radicals | does not exist (γ_6 and now γ_7 have Galois group S₅) | proved |
| general exact formula | finite determinant/root formula of `GAMMA_M.md` (an algorithm) | repo |
| **Γ_m upper bound, m ≥ 4** | largest root of x^{(m−4)/2}(2x²−3x−1)=2(x−2) (m even), x^{(m−3)/2}(2x²−3x−1)=(x−2)(x+1) (m odd) | new, proved |
| **γ_4** | (1+√7)/3 = 1.2152504370 | new, certified |
| **γ_7** | root of 26x⁵−53x⁴+47x³+100x²−104x−128 = 1.4323935340 | new, certified |
| **γ_8 through γ_11** | ≥ 1.436176, ≥ 1.438279, ≥ 1.439583, ≥ 1.439602 respectively | Certified lower bounds. Exact fixed-orientation values and isolating intervals in §2 |

## Layout

| file | what it does |
|---|---|
| `gamma_lp.py` | LP model of one ring tournament, value g_T by bisection |
| `search.py`, `extend.py`, `anneal.py` | tournament search: hill climbing, pair insertion, annealing |
| `exact_poly.py` | numerical optimum → exact minimal polynomial (active paths, 80-digit refinement, minors) |
| `make_witness.py` | tournament → witness file (bits + active paths with positive kernel) |
| `verify_lower.py` | exact algebraic lower bound with the repo's `lower` routine |
| `verify_rational.py` | exact rational lower bound from rounded LP weights |
| `gamma4_cert.py` | γ_4 = (1+√7)/3 with the repo's own tree machinery |
| `gamma_tree.py` | upper-bound trees with back paths of any length (search + exact verify) |
| `gamma_cert.py` | repo discovery at a custom threshold (shows the k = 7 failure of short paths) |
| `limit_upper.py` | Γ_m: recursion limit, closed form, exact check m = 4…40 |
| `run_checks.py` | re-runs every certified claim from saved files |
| `tree4-7.json`, `gmt4_exact.json` | upper-bound certificates |
| `witness*.json`, `rational_m*.json`, `best*.json` | lower-bound witnesses, tournaments |
| `logs/` | raw search logs |

## Reproduce

Python 3.12+, `numpy scipy sympy mpmath`. Run from `theorem/gamma_m_study`. Keep the [verification package](../paper2/review-for-ilya-2026-12-24/verification/) in place.

~~~sh
export GARDENIA_REPO="$(cd ../.. && pwd)"
python3 run_checks.py                      # all certificates, no LP trusted (~3–5 min)
python3 limit_upper.py check               # closed form of Γ_m
python3 gamma_lp.py                        # LP values of repo witnesses
python3 extend.py best9.json 10 7          # search: insert a pair into the m=9 ring
python3 gamma_tree.py search 7 "-128,-104,100,47,-53,26" 1.432393 1.4323936 /tmp/t7.json   # ~10 min
~~~

# DRAFT07 | Claim and evidence map
Page references are for the 23-page English revision. S01–19 are under evidence/z_state/paper3. Later studies are at archive root. All predictions are conditional on the respective model.

|Pages|Claim and check|Scope|
|---|---|---|
|1–2,16|Model in main.tex, end.tex. Compare S02/verify.py, S05/certificate.py and S22/model.py.|Power is normalized. The reference conversion, filter times and nonlinear absorption law are assumptions.|
|2–3|Theorem 1. main.tex sign change and cubic expansion. S02/widths.csv and checks/independent.py direct quadrature. Figure 1 from checks/plots.py.|Finite-time plotted gap is numerical. Equal peak and mean at switch-on only.|
|3–4|Theorem 2. Trace argument, injection, density and topology in main.tex. No numerical surrogate.|Finite-slice continuity, an entire exact trajectory, peak 0.05, zero initial filters and a known unit step. No assertion of globally stable inversion.|
|4–5,16|Theorem 3. S05/certificate.py, paths.csv, checks/audit02.py, independent.py. Figure 2 from paths.csv.|Positive common interval over the stated rectangle. Single-power roots and cutoff time are estimates.|
|5–6,16|Proposition 1. inference.tex and end.tex. checks/independent.py and verify04.py. S16/static.txt rows sweep=0.|Moving domain, one Gaussian channel. Coincidence requires unrestricted nuisance baselines across alternatives. No continuum collision certified from signs alone.|
|7–8,16–17|Theorem 4 and attainable bound. S19/audit.py, robust.py, results.txt, check.py. Independent dense diffusion and Toeplitz solves in checks/independent.py.|Exact inequalities, floating-point evaluation, specified finite model.|
|8,16–17|External reference. S19/location.py and location.txt. checks/audit02.py for off-frequency bin integration. Figure 3 uses S19 projected metrics.|Grid check is weaker than the margin argument. Phase reference is external, not fitted from test noise.|
|9|S20/certificate.py, final.py, report.md, numeric.csv, witness.csv.|Uniform-in-space transport. Two extreme errors are separate trials. Actual power is common within a pair. Joint example assumes a local absorption meter.|
|9–10|S21/upper.py, lower.py, final.py, report.md and checks.csv.|Common normalized conductivity. Mode residual control is part of the certificate.|
|10–12|S22/upper.py and rational.py, report.md, data.csv, extra.csv and verify.py.|Common physical edge coordinate. The full bound does not certify a nonempty ramp interval.|
|12–13|checks/timecheck.py and time.csv, S22/run.py, checks/verify04.py.|Time to 1 mm at nominal input. Tightened quadrature and time and space refinement. No absolute instrument accuracy follows.|
|13–15|Synthesis and interpretation. Compare Appendices C–E, plus S25/direct.py, direct.csv and Classen/de Baar.|Conditional physical implications. Heating-to-width coefficient is illustrative.|
|16–17|Free law and finite-model diagnostics. S05/certificate.py, S19/robust.py, location.py, checks/verify04.py.|Statistical and width models differ.|
|17–19|Analytic rank and contrast. laws.tex, S23/report.tex and S23Audit/audit.tex. S23Audit/check.py checks one rescaled mode.|Smooth nonconstant F, positive Gaussian weighting, rich transient class. No hardware reachability theorem.|
|19–20|S23/laws.py, early.csv, moving.csv and fem.csv, S23Audit/check.txt. For the 96-volume baseline see S22/threshold.py and extra.csv.|One unlabelled scalar observation, conditional Gaussian decision result.|
|20–21|preparation.tex, S24/certify.py, prep.py, tests.csv and check.py. Compare S25/direct.py.|Separate heating has no direct current effect by hypothesis. In the single-channel case at U the contrast proof is limited to 0 < ε ≤ 0.001.|
|21–22|time.tex, S25/initial.csv, results.csv, extra.csv, tight.csv, width.csv, stress.csv and comparison.txt. confirm.py and qa/confirm.log repeat the 2 mm baseline on refined grids.|Numerical. Fixed edge during finite drive versus fractional edge for stopping. No incident energy difference after identical pulses.|
|23|Bibliography. See SOURCES.md.|No priority claim.|
|13–15|S26/check.py, groups.csv, curves.csv, crossings.csv, recheck.py. Equations (17)–(18) in events.tex.|Free-flight identity after truncation. Level 12 mm is illustrative. Digitized heating curves are secondary data.|
|14|S27/joint.py, evaluate.py, segment.py and verify.py. Data in endpoints.csv, margins.csv, segment.csv.|Two half-ranges, three discretizations. Shared diagonal versus full product. No global continuum extrema.|

S21/flux.py includes the constant-weight counterexample to dropping the boundary term. The proof uses both initial data and weight nonnegative and nonincreasing. S22/threshold.py reproduces the single-threshold value at the symmetric rise. The fixed midpoint differs from the nominal time test at U + 3 micrometres. S23 numbers on a different grid need not agree in their final digits. The root gap and the certified inner interval are separate quantities.

## Replay index for earlier studies
Most exploratory work informs the choice of scenarios. Only rows above support claims in the paper.
* 01-timing — evidence/check_01_05.sh — pilot.py
* 02-proof — evidence/check_01_05.sh — verify.py
* 03-max-gap — evidence/check_01_05.sh — bounds.py, crosscheck.py, plot.py, stress.py
* 04-regimes — evidence/check_01_05.sh — certificate.py, focus.py, near.py, plot.py, quick.py, scan.py, threshold.py, validate.py
* 05-threshold — evidence/check_01_05.sh — certificate.py, plot.py, simulate.py
* 06-window — verify_all.sh — certificate.py, limits.py, previous.py, refine.py, render.py, search.py
* 07-feedback — verify_all.sh — certificate.py, previous.py, render.py, train.py
* 08-diagnostics — verify_all.sh — bounds.py, render.py
* 09-two-probes — verify_all.sh — bounds.py, previous.py, render.py
* 10-three-probes — verify_all.sh — check.py, previous.py, render.py
* 11-minimax — verify_all.sh — constants.py, optimize.py, previous.py, render.py
* 12-gap — verify_all.sh — bound.py, constants.py, geo.py, previous.py, render.py, thermal.py
* 13-boundary — verify_13_19.sh — cert.py, explore.py, geo.py, refine.py, render.py, upper.py
* 14-constant-chi — verify_13_19.sh — compare.py, core.py, geo.py, lower.py, numeric.py, previous.py, render.py, verify.py, witness.py
* 15-temporal-chi — verify_13_19.sh — core.py, geo.py, lower.py, numeric.py, previous.py, render.py, verify.py, witness.py
* 16-spatial-chi — verify_13_19.sh — checks.py, core.py, geo.py, lower.py, previous.py, render.py, solve.py, static.py, test.py
* 17-channels — verify_13_19.sh — channels.py, core.py, geo.py, lower.py, previous.py, render.py, solve.py, verify.py
* 18-information — verify_13_19.sh — active.py, ceiling.py, core.py, filters.py, geo.py, lower.py, phase_grid.py, previous.py, render.py, verify.py
* 19-phase — verify_13_19.sh — audit.py, check.py, filters.py, location.py, render.py, robust.py

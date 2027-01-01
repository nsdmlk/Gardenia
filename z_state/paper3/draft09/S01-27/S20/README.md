# Gardenia 20 · One pair, common command, joint decision

Internal research note for the third paper. No experimental data or validation. The PDF and report.md give the model, assumptions, inequalities and limitations in Russian. All quoted widths of successful sets are FULL lengths, not radii.

## Run in a writable extracted folder

Python 3.12, mpmath 1.3.0, NumPy 2.3.5, SciPy 1.17.0. The numerical run can take several minutes. Avoid Python -O. Shell scripts use temporary copies. No network required.

    sh check.sh
    sh check.sh full

The first command checks the archived data, S05 root and sign assertions and S20 interval inequalities. The full command also regenerates all 73 numerical rows and 14 same-input witnesses and compares to the supplied tables. Floating-point last digits can vary. Numerical tests are not proof of completeness. For a new PDF execute python3 render.py in a copy with ReportLab and Debian DejaVu fonts. No need to regenerate the tables first.

- model.py uses the Gardenia constants from S05 (license included). previous.py is the S05 sign and threshold certificate. It also tests other scenarios unrelated to this paper. The free-speed monotonicity and positive-branch checks and sign on [1 mm,U) are used here.
- certificate.py implements the uniform bound and the linear thermal comparison. final.py validates the stated sufficient rectangles and the broad geometry and diagnostic exclusions. final.txt is the reference run. Values printed for inspection are interval midpoints. The tests use directed interval comparisons. The analytic inequalities are explained on pp. 2–6. This is not machine verification of the arguments themselves.
- optimize.py is an optional duration scan with a common loose outer width. Refined rectangles in final.py have their own z and are tested separately. No claim of optimality.
- numeric.py calculates endpoint root differences by two methods. Times gap_us after a 10 µs probe and main_us in µs. ratio multiplies second power. offset_mm is radial beam misalignment. chi in m²/s. err is fractional. cold_nm and hot_nm are roots in W0−U at +err and −err respectively, using a residual at 2 ms after switch-off. cold_pp/hot_pp are readings at these respective roots, not observations at one common width. Roots need not be unique. The signed difference is a proxy only.
- witnesses.py tests both states at exactly the same W0 and delivered power. In witness.csv cold_nm, hot_nm are final signed offsets from U, not roots. S columns are first-probe percentages. The two methods share model constants and initial profile formulas. They use different spatial operators, integrators and quadratures.
- DRAFT02_insert.tex and CHANGES.md give the proposed addition and scope edits. The original article is unchanged. Source links are on PDF p. 8 and in sources.txt.

## Details of the comparison

Use the inner layer for a lower solution, the outer layer for an upper one. The Neumann supersolution at the centre may have a cusp with negative inward derivative. The energy decay uses the mixed first eigenvalue and holds for spatially uniform, piecewise continuous time-varying chi bounded below. Require bounded piecewise continuous inputs, common geometry and existence of the regular moving-layer solutions until passage. If a hot solution exits below u during the pulse, the hot passage conclusion already holds. Otherwise integrate the weighted decrement up to the end plus 1 ms. If the trajectory first crosses U earlier, the unweighted decrement after that crossing dominates its discounted counterpart, and f is nonpositive there. The cold decrement upper bound is valid until the first attempted loss of the strip. Values of K beyond the efficiency switch are positive and finite, so the exponentially small filter tail cannot reverse growth at the switch. Near U the cold margin of 0.1 nm at 4 ms dominates the tail and f is increasing. Once an unforced path moves up in the strip it cannot turn back through that level because the tail only decreases. It cannot hit the higher free root from below with positive current. Sign checks come from previous.py.

Beta uses the integrated Taylor series for the centred Gaussian on a half-layer, with an alternating remainder bounded by the first omitted term. The L² moment uses the doubled exponent. For the moving temperature distance, heating ends at 10 µs and the decision horizon is at most 1 ms. The barrier over v is independent of the activation times. The growing part is bounded by exp(V·10 µs). The noise bound is conditional on the stated independent white channels or on noise obtained by adding independent components to them. It does not cover arbitrary channel covariance or extra sensors.

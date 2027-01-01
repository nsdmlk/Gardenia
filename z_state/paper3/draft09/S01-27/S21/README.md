# Gardenia 21 | Internal transport barrier
Read report.md or the Russian PDF. No live data, no hardware validation. All lengths refer to full intervals. Run in a disposable copy with Python 3.12, mpmath 1.3.0, numpy 2.3.5, scipy 1.17.0. Do not disable assertions.

    sha256sum -c SHA256SUMS
    python -B previous.py
    python -B final.py
    OPENBLAS_NUM_THREADS=1 python -B numeric.py
    python -B compare.py

The first two Python programs check S05 signs and S21 scalar inequalities. certificate.txt and signs.txt contain reference output. Midpoints are printed, inequalities use interval comparisons. The last two programs regenerate checks.csv (up to several minutes) and compare with reference.csv. FD uses the centred setting only. The roots refer to the two opposite endpoint trials, not to two different commands on one shot. Each program uses the model constants in SI. S21 is a mathematical argument supported by interval arithmetic, not formal verification. Model and S05 sign code adapted from Gardenia (license supplied). For PDF regeneration use python render.py with reportlab and DejaVu Sans fonts.

- upper.py implements pages 3–4 and the early radiometry bound. For the optional spectral estimate replace s by s'=s−0.99(Z/u)L D exp(vP*), b by b'=0.99(Z/u)L a/√3 and use rate λ−1.98v max B. For positive rate and b'>s'>0 integrate the positive part to get k+·1.98 max B·(b'−s'−s' log(b'/s'))/(F0 rate) plus 0.1 nm. Otherwise use the fluence estimate. The comparison is valid only with common normalized coefficients.
- lower.py implements pages 5–6. Root seeds use SciPy and high precision then interval signs, without assuming completeness. final.py checks trial margins and classification. certificate.py supplies basic bounds. The program previous.py includes unrelated legacy S05 tests. Only free-speed checks are needed here.
- checks.csv and reference.csv contain 66 computed rows. Independent refers to different discretizations and time solvers, sharing the width law and preparations. No claims about real measurement precision follow from solver agreement.

DRAFT05 addendum. flux.py verifies the corrected edge term. Run after the main checks. The TeX fragments follow the current manuscript. Historical notes refer to their original revisions.

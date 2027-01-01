Gardenia 11 — three probes with unknown affine background
Python 3 and mpmath. Keep assertions enabled.
    python3 previous.py
    python3 constants.py
    python3 optimize.py > repeat.txt
    diff results.txt repeat.txt
previous.py retains the earlier free-root checks. constants.py includes the inherited 10 ms checks and the new bounds for 48 ms. optimize.py checks the surrogate global optima for six speed caps. The search hints only seed brackets. Exclusion covers the complementary intervals. Rows after each speed are lower/upper endpoints printed to nearest 10 decimals (use assertions for proof), subdivision counts, then the signed scores for schedules 0/2/10 and 0/2/4. Negative scores do not certify separation. Rounded runs print the midpoint, critical radius, cold upper and hot lower. Scripts verify scalar inequalities, not PDE comparison, measurement feasibility or optimality in the full physical model.
Optional PDF rendering: python3 render.py with reportlab and system DejaVu fonts. report.txt uses UTF-8, ~ separates pages. License retained for Gardenia code.

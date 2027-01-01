# Gardenia 22. Fixed physical edge and finite ramps
Internal working note, not experiment. Read report.md or the Russian PDF. No unpublished data are needed. Python 3.12, NumPy 2.3.5, SciPy 1.17, mpmath 1.3.0. Use a writable copy and enable assertions. Default Python on Linux:

    sha256sum -c SHA256SUMS
    python -B previous.py
    python -B upper.py
    python -B rational.py
    python -B verify.py

Full replay regenerates both numeric tables before comparing to reference.csv and extra_ref.csv. Allow several minutes.

    export OPENBLAS_NUM_THREADS=1
    python -B run.py
    python -B extra.py
    python -B verify.py

PDF regeneration uses reportlab and Debian DejaVu fonts with python render.py. Study22.tex is the exact insertion in Section 10 after Study21.tex. Add the wagner22 reference from DRAFT05 end.tex if porting elsewhere. Original model constants and sign script adapted from Gardenia. previous.py includes legacy checks beyond the free-speed signs needed here. Interval scripts print midpoints. rational.py checks the final upper bound using rational enclosures independently of mpmath but assumes the derivative and current multiplier bounds checked in certificate.py and upper.py. Numerical simulation uses a shared model with independent spatial and time discretizations. No numerical root is claimed to be a rigorous lower bound.

Data key: core in square metres per second, edge one quarter of core, physical edge U/8. R_us=0 is the previous double rectangle. Positive R is a symmetric equal-area ramp. Negative R denotes the full-peak triangle of rise duration abs(R), outside the principal equal-area comparison. The -1000 roots are outside the local initial-width class. *_nm columns are offsets relative to U; gap_nm is hot minus cold at two opposite power errors. *_pp use incident-energy normalization up to the first peak or end of the reference probe. tc_s and th_s refer to W0=U+3 micrometres and nominal power, with free evolution from three milliseconds after power-off. delay_ms is cold minus hot time. extra.csv uses paired trials at one common width per mesh and common scale, including a 10 microsecond fall. The endpoint columns there are signed final width offsets. Exact power timing and profile preparation are specified in run.py and extra.py.

DRAFT05 addendum. threshold.py computes the minimax threshold from extra.csv. Run after the main checks. The TeX fragments follow the current manuscript. Historical notes refer to their original revisions.

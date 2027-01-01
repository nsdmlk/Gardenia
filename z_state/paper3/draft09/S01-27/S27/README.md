# S27 | Joint mismatch of actual inputs and initial widths

Run in S27 with sibling S25 (initial.csv, run.py, sim.py) and S26 (crossings.csv) present. The original S25 source and S26 crossing data are inputs. No network. Python 3.12 with NumPy and SciPy. Keep units in headers. Commands use two workers by default.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
    python -B joint.py
    python -B evaluate.py
    python -B segment.py
    python -B verify.py

The first and third scripts regenerate endpoints.csv and segment.csv. The second creates margins.csv. verify.py checks stored outputs without regenerating the thermal trajectories. It rewrites the free speed independently, uses DOP853 with an event instead of a flight-time integral on all 204 endpoints, then rechecks order and extrema. FD96 and FV64/FV128 share physics and differ in spatial scheme and time integrator. Neither is an independent experiment.

The exact criterion and its assumptions are in DRAFT07 §12, equations (17)–(18). A diagonal set of pairs cannot generally be replaced by its Cartesian enlargement. On the discrete grids the latter can be checked by subtracting the largest hot crossing time from the smallest cold one. A negative result on any pair of allowed trials is sufficient to refute a uniform positive guarantee in the computed table. An all-positive sample never proves robustness between nodes. The field nonadditivity_us is the joint minimum minus the sum of the two one-coordinate minima plus the nominal gap, in microseconds. Small residuals show that the reversals here do not require a strong nonlinear interaction.

The two half-ranges are scenarios. Coordinates are deviations per branch relative to W0 = U+2 mm and to the original applied pulse amplitude. C has the lower initial excess and H the higher. In the companion segment test scale deviations (-r,+s) for C and (+r,-s) for H by the fraction column. The sign checks were chosen after inspecting the table to localize a possible zero. They do not enclose a continuum PDE solution. Output precision should not be interpreted as physical resolution. Equal terminal widths imply equal free histories only after current truncation, under the same free drift. This does not imply equal earlier heating, equal temperature, or impossibility for other observation models.

The 34 endpoint states per pair per scheme count 17 settings for each branch including one shared origin. The nine matched settings and the 81 independent pairs are alternatives on each scale, not repeated samples. A changed incident power changes the energy. The matched rows alone test identical actual input and equal initial width. The prepared pair is a numerical initial condition, not a claim of exact physical reachability at perturbed widths.

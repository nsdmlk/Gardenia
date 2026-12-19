# Cycle 1 numerical checks

Run from the repository root in a clean Python 3.12 environment.

```sh
python -m pip install -r requirements-lock.txt
python -m pip install --no-deps --no-build-isolation -e .
python docs/novelty/revision_checks.py --out results/revision
```

The script reads the [published time pairs](../../../src/gardenia/data/table2.csv) from [Chatziantonaki et al., Table 2](https://doi.org/10.1088/0741-3335/55/11/115012). The timing fits use the [archived activation widths and calibration](../../closure/evidence/extended) through the existing quadrature grid in [eccd_inverse.py](../eccd_inverse.py). The output files in this directory are a reference run with NumPy 2.3.5 and SciPy 1.17.0. Compare rounded quantities across platforms.

| File | Interpretation |
| --- | --- |
| equal_current.csv | Immediate activation, local inverse aspect ratio, threshold 1 mm. Replace the total B current before the overlap factor by the A current at every width. Retain the B deposition width, efficiency and overlap. Positive G means B reaches the threshold earlier. The last column is a second integration by DOP853. This control does not impose equal injected power. |
| epsilon.csv | Change only the inverse aspect ratio, then recalibrate the time scale on aligned A at 124.7 mm for each convention. Time errors pool both profiles at each offset. |
| ratio_errors.csv | Signed relative discrepancies in the ten immediate aligned ratios, using split quadrature for both conventions. |
| order.csv | Minimum uniform weak-order perturbation over all 184756 merges and offsets from 0 through 2000 ms. The last column requires the delayed width to be no greater than the starting width. An example offset need not be unique. |
| clock_checks.csv | Smallest signed adjacent gap in the alternating order X1,Y1,... after two alternative transformations of delayed times. A positive minimum confirms strict order. |
| timing_fits.csv | Conditional fits for fixed and fitted gain. The multiplier b acts on the entire delayed prediction. Each additive intercept is reported in ms, repeated across channels when shared. |

A0, B0, A1, B1, A2, B2 denote profiles A and B at offsets of 0, 1 and 2 cm. The [normalization audit](../ROBUST.md), [mixed-integer check](../review_milp.py) and [synthetic control generator](../review_controls.py) document related checks. The latter writes controls.csv and impact.csv in its own directory.

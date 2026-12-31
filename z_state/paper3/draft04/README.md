# Gardenia · Paper 3 · DRAFT04

[Maxim Kovalev's original evidence archive](Gardenia_Paper3_DRAFT04_Evidence.zip) contains the manuscript, the Overleaf project, the Russian audit and studies S01–S22. It is preserved as received on 31 December 2026. The study numbers inside the archive are independent of the numbering in the parent folder.

The [review in Russian](review/REVIEW_RU.md) identifies a missing edge flux term in S21. The corrected identity preserves the monotonicity used in the comparison. The correction is proposed in the review and has not been applied to the archived manuscript.

| Material | Purpose |
|---|---|
| [Independent solver](review/independent.py) · [results](review/independent.txt) | Check S22 root differences, suppression times and the detection threshold for a 100 µs rise |
| [Comparison](review/comparison.txt) · [logs](review/logs/) | Compare repeated calculations with the supplied tables and certificates |
| [Reproduction script](review/reproduce.sh) | Re-run the scientific checks on a temporary copy |

## Local use

From this directory, extract the two archives once. The extracted directories are ignored by Git. The outer ZIP has SHA-256 digest `ce6fc09f869d2bb60fcf68849925026d8d4403be2c6fb66d75aa80c39e124ac1`.

```sh
unzip -n Gardenia_Paper3_DRAFT04_Evidence.zip -d original
unzip -n original/Gardenia_Paper3_DRAFT04_Overleaf.zip -d overleaf
python3 review/compare.py
```

Open `original/Gardenia_Paper3_DRAFT04.pdf` to read the manuscript or use `overleaf/main.tex` to compile it. The archive also includes `original/CLAIM_EVIDENCE.md`, which maps individual claims to the calculations.

For the independent S22 calculation, run `python3 review/independent.py` with NumPy and SciPy. For the complete replay run `sh review/reproduce.sh` with the dependencies listed in the review, including mpmath, Matplotlib, sha256sum and pdftoppm. Run Python with assertions enabled. All observations in this study are synthetic.

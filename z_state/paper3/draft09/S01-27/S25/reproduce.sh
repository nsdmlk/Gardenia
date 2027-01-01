#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for step in prepare run extra held width weak direct plot; do
  python -B "$step.py"
done
python -B roots.py > roots.txt
python -B check.py > comparison.txt
tail -1 roots.txt
tail -1 comparison.txt

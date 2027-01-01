#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python -B audit28.py > audit28.txt
python -B bounds.py > bounds.txt
python -B model.py > model.txt
LC_ALL=C sort -o model.txt model.txt
python -B verify.py > verify.txt
python -B plot.py
tail -1 bounds.txt
tail -1 verify.txt

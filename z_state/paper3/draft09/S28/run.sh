#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python -B test28.py > step.txt
python -B independent.py > independent.txt
python -B paired.py > paired.txt
python -B certificate.py > certificate.txt
python -B plot.py
python -B check.py > check.txt
cat check.txt

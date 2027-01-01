#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
python -B certify.py
if [ "${1:-}" = full ];then
 python -B prep.py
 python -B plot.py
fi
python -B check.py

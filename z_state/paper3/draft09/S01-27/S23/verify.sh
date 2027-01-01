#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
if [ "${1:-}" = full ];then
 python -B early.py
 python -B moving.py "${WORKERS:-3}"
 python -B fem.py
 python -B plot.py
fi
python -B signs.py
python -B check.py

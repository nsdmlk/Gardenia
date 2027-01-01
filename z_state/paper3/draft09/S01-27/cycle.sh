set -eu
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
(cd S26 && python -B check.py && python -B recheck.py && python -B plot.py)
(cd S27 && python -B joint.py 3 && python -B evaluate.py && python -B segment.py && python -B verify.py)
echo 'S26 and S27 PASS'

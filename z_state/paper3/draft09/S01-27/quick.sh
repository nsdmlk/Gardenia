set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
for j in evidence S20 S21 S22 S23 S23Audit S24 S25; do (cd $j && sha256sum --quiet -c SHA256SUMS); done
(cd checks && python -B verify04.py)
(cd S21 && python -B flux.py && python -B compare.py)
(cd S22 && python -B verify.py && python -B threshold.py)
(cd S23 && sh verify.sh)
(cd S23Audit && python -B check.py)
(cd S24 && sh verify.sh)
(cd S25 && sh verify.sh)
(cd S26 && sha256sum --quiet -c SHA256SUMS)
(cd S27 && python -B verify.py)
echo 'Quick checks PASS'

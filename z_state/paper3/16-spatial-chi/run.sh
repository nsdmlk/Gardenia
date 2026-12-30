set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 previous.py > roots.out
python3 lower.py > bounds.out
python3 checks.py > checks.out
python3 static.py > static.out
python3 test.py > grids.out
echo PASS

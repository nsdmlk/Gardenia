set -eu
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
python3 previous.py > roots.out
python3 verify.py > intervals.out
diff -u results.txt intervals.out
python3 numeric.py > grid.out
python3 compare.py

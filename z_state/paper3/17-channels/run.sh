set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 previous.py > roots.out
python3 channels.py > intervals.out
diff -u intervals.txt intervals.out
python3 solve.py > grids.out
python3 verify.py grids.out > checks.out
echo PASS

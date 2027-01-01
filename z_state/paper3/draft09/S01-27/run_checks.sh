set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
z=evidence/z_state/paper3
case "$1" in
1) (cd evidence && sh check_01_05.sh)
(cd "$z" && sh verify_all.sh && sh verify_13_19.sh)
(cd "$z"/02-proof && python verify.py)
(cd "$z"/05-threshold && python simulate.py)
(cd "$z"/19-phase && sh run.sh && for f in robust results location; do cp $f.out $f.txt;done)
python checks/plots.py ;;
2) (cd S20 && sh check.sh full)
(cd S21 && python previous.py && python final.py && python numeric.py && python compare.py && python flux.py)
(cd S22 && python previous.py && python upper.py && python rational.py && python run.py && python extra.py && python verify.py && python threshold.py)
(cd checks && python independent.py && python audit02.py && python timecheck.py && python verify04.py) ;;
3) (cd S23 && sh verify.sh full)
(cd S23Audit && python check.py)
(cd S24 && sh verify.sh full) ;;
4) (cd S25 && sh reproduce.sh) ;;
*) exit 2;;
esac
echo "PASS group $1"

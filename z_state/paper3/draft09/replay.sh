#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
t=$(mktemp -d)
echo "Working copy $t"
export MPLCONFIGDIR="$t/mpl"
cp -R S01-27 S30 S31 S32 "$t/"
(cd "$t/S01-27" && sh quick.sh)
(cd "$t/S01-27/S20" && sh check.sh)
(cd "$t/S01-27/S26" && python -B check.py)
python -B S33/check.py
(cd "$t/S30" && sh run.sh)
(cd "$t/S31" && sh run.sh)
(cd "$t/S32" && sh run.sh)
for f in S31/new.csv S31/profiles.csv S32/cycles.csv S32/schema.csv; do cmp "$f" "$t/$f"; done
if [ "${1:-}" = extended ]; then
 cp -R S28 S29 "$t/"
 (cd "$t/S01-27" && sh run_checks.sh 1)
 (cd "$t/S28" && sh run.sh)
 (cd "$t/S29" && sh run.sh)
fi
echo 'REPLAY PASS'


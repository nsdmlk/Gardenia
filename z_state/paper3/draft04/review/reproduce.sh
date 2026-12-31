#!/bin/sh
# From the unpacked package. Uses a private copy and keeps it for inspection.
set -eu
here=$(CDPATH='' cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 "$here/compare.py"
work=$(mktemp -d)
echo "Working copy: $work"
cp -R "$here/../original/." "$work/"
cd "$work"
(cd evidence && sh check_01_05.sh)
(cd evidence/z_state/paper3 && sh verify_all.sh)
(
  cd evidence/z_state/paper3
  (cd 13-boundary && sh verify.sh > repeat.txt && diff -u results.txt repeat.txt)
  for d in 14-constant-chi 15-temporal-chi 16-spatial-chi 17-channels 18-information 19-phase
  do
    (cd "$d" && sh run.sh)
  done
)
(cd S20 && sh check.sh full)
(cd S21 && python3 previous.py && python3 final.py && python3 numeric.py && python3 compare.py)
(cd S22 && python3 previous.py && python3 upper.py && python3 rational.py && python3 run.py && python3 extra.py && python3 verify.py)
(cd checks && python3 independent.py && python3 audit02.py && python3 timecheck.py && python3 verify04.py)
(cd evidence/z_state/paper3/02-proof && python3 verify.py)
(cd evidence/z_state/paper3/05-threshold && python3 simulate.py)
python3 "$here/compare.py" "$work"
(cd evidence/z_state/paper3/19-phase && for f in results robust location; do cp "$f.out" "$f.txt"; done)
python3 checks/plots.py
for f in shape pulse phase; do
  pdftoppm -scale-to 720 -singlefile "$f.pdf" "$f-new"
  pdftoppm -scale-to 720 -singlefile "$here/../overleaf/$f.pdf" "$f-ref"
  if cmp "$f-new.ppm" "$f-ref.ppm"; then
    echo "$f: pixel match"
  else
    echo "$f: inspect renderer or content differences"
  fi
done
python3 "$here/independent.py"

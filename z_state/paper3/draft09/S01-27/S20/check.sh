#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
sha256sum -c SHA256SUMS
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp ./*.py ./*.csv final.txt "$tmp/"
cd "$tmp"
python3 previous.py > prior.out
python3 final.py > current.out
diff -u final.txt current.out
if [ "${1:-}"x = fullx ]; then
 mv numeric.csv numref.csv
 mv witness.csv witref.csv
 python3 numeric.py > full.log
 python3 witnesses.py
 python3 - <<'PY'
import numpy as np
for name,ref in [('numeric','numref'),('witness','witref')]:
 def read(key):return np.loadtxt(key+'.csv',skiprows=1,dtype=str,delimiter=',')
 a,b=read(name),read(ref)
 assert (a[:,0]==b[:,0]).all()
 np.testing.assert_allclose(a[:,1:].astype(float),b[:,1:].astype(float),rtol=1e-6,atol=3e-4)
PY
fi
echo PASS

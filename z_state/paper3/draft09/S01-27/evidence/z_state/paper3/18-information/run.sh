set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 previous.py > roots.out
python3 ceiling.py > ceiling.out
python3 filters.py > results.out
python3 verify.py > checks.out
python3 active.py > active.out
python3 - <<'PY'
import numpy as np
x=np.loadtxt('active.out',usecols=(4,5,6))
assert np.allclose(x,np.loadtxt('active.txt',usecols=(4,5,6)),rtol=1e-4,atol=1e-6)
assert max(abs(x[2:4]-x[4:]).flat)<.001
print('PASS')
PY

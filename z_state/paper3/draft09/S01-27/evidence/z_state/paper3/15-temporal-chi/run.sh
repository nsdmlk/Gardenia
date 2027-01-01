set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 previous.py > roots.out
python3 verify.py > intervals.out
diff -u results.txt intervals.out
python3 numeric.py > grid.out
python3 - <<'PY'
import numpy as np
g=np.loadtxt('grid.out')
assert np.allclose(g,np.loadtxt('numeric.txt'),rtol=2e-6,atol=1e-9)
for i,(x,lo,hi) in enumerate([(0.0014,[-.012789,.008370,.174012],[-.010329,.010774,.176105]),(.006,[-.050538,.032287,.360860],[-.048166,.034491,.362471])]):
 a=g[i::2]
 assert (a[:,1]==x).all() and (a[:,2:5]>lo).all() and (a[:,2:5]<hi).all()
 assert abs(a[2,5]-a[1,5])<3e-8
print('PASS: interval and independent grid checks')
PY

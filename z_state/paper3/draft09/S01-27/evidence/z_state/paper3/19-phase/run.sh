set -eu
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 audit.py > results.out
python3 robust.py > robust.out
python3 location.py > location.out
python3 check.py > checks.out
python3 - <<'PY'
from pathlib import Path
def select(file, prefix):
 return [float(s.split()[-1]) for s in Path(file+'.out').read_text().splitlines() if s.startswith(prefix)]
assert .0625<select('robust','lower 5 4 0 0 ')[0]<.0626
assert .042<select('location','location 128 0 0 3 10 ')[0]<.043
assert .049<select('robust','fixed 0 0 20 0 128 3 ')[0]<.05
assert 'PASS' in Path('checks.out').read_text()
print('PASS')
PY

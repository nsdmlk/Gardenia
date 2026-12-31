"""Check constants for passive delays 0..49 ms. Run with python-flint."""
import sys
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'16-common-command'))
with redirect_stdout(StringIO()):
    import bounds as b

A, F, w0, d, root = b.A, b.F0, b.w0, b.d, b.root
p = A('1.9')
hi, lo = b.hi, b.lo
q, k1, k0, C = b.q, b.k1, b.k0, b.growth
lmax, lmin = A('.20'), A('.11')
mx = p*A('1.01')
mn = p*A('.99')
mass = mx*lmax
eta = A('.0004')
assert mass < b.larger and b.amp+q*mass < A('.042')
assert hi < 60 and b.c.overlap(hi,d,b.b) < A('.296')
assert C*k1*mx*lmin*A('.296')*(1+3*(b.amp+q*mx*lmin)/F) < A('.003')
assert k0*(1-b.tail)*mn*lmax*A('.294') > C*A('.003')
assert 52*b.r+mass*A('.312')*A('.004')/F < C.log()
assert b.factor*b.feedback*mass < eta
tau = 1/b.c.decay(w0)
rate = A('3.6')
assert rate < b.c.decay(hi)
kappa = rate-3*q*mx
assert kappa > 0
def mean_decay(x):
    return -(-x).expm1()/x

# Bound the response to an extra interval or an increment of pulse power.
kminus = k0*(1-b.tail) - C*k1*eta/(1-eta)
base = kminus*A('.294')
assert base > 0
# For fixed control the width effect of an uncertain initial profile divided
# by base * power * length bounds relative length saving and equivalent power.
coeff = C*k1*A('2.95')/((1-eta)*F*base)
mode = b.c.mode(hi,d,b.b)
pair = coeff*A('.00898')*mode*mean_decay(kappa*lmin)
# No spectral assumption within the pulse for the L1 bounds.
potential = mean_decay(-3*q*mx*lmax)
shape = coeff*A('.009')*hi*potential/(8*d*root)
all_profiles = coeff*A('.009')*hi*potential/(d*root)
alpha = rate*tau
assert alpha > A('.994')
assert pair < A('.0236') and shape < A('.006') and all_profiles < A('.048')
print("tau (ms)",tau,"rate in Lambda",alpha)
for name, val in [("two cosine amplitudes",pair), ("equal peak and mean",shape),
                  ("all profiles bounded by 0.009",all_profiles)]:
    print(name,"coefficient",val)
    if name != "two cosine amplitudes":
        # Contractivity and largest fixed interval give min(1,4/pi exp(-rate*t)).
        val *= 4/b.pi
    for target in [A('.02')/A('.99'), A('.01')]:
        cutoff = (val/target).log()/alpha if val > target else A(0)
        print("target",target,"sufficient Lambda",cutoff,"time (us)",cutoff*tau*1000)
assert pair*(-alpha*A('.16')).exp() < A('.02')/A('.99')
assert pair*(-alpha*A('.87')).exp() < A('.01')
assert all_profiles*4/b.pi*(-alpha*A('1.12')).exp() < A('.02')/A('.99')
assert all_profiles*4/b.pi*(-alpha*A('1.83')).exp() < A('.01')
assert shape < A('.01') and shape < A('.02')/A('.99')
print("PASS")

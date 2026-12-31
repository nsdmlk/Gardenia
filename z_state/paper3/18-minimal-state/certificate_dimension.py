"""Interval arithmetic for Paper 3 / 18. Units mm and ms."""
import sys
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "17-delay"))
with redirect_stdout(StringIO()):
    import bounds_delay as prior

b = prior.b
A, F, pi = b.A, b.F0, b.pi
z, y = b.hi, b.lo
q, d = b.q, b.d
k0, k1, eta = b.k0, b.k1, prior.eta
pmin, pmax, tau = prior.mn, prior.mx, prior.tau
a, rho = A(".009"), A(".01")
budget = rho/(1+rho)
C = A("1.002")
assert (3*b.r+A(".004")*prior.mass*A(".312")/F).exp() < C
km = k0*(1-b.tail)-C*k1*eta/(1-eta)
kp = C*k1/(1-eta)
assert km > 0
assert b.c.overlap(z,d,b.b) < A(".2955")
assert b.c.overlap(y,d,b.b) > A(".294")
assert F+3*A(".042") < A(".76")
L0, L1 = A(".122"), A(".140")
theta = a+q*pmax*L1*A(".76")
slope = 8*(8*theta-(8*theta).exp()).exp()
assert C*k1*pmax*L0*A(".2955")*(1+3*(a+q*pmax*L0*A(".76")/2)/F) < A(".003")
assert k0*(1-b.tail)*pmin*L1*A(".294") > A(".003")*b.growth

# Equal means of arbitrary peak heights, and a conservative noise budget.
mass = prior.all_profiles
diam = mass*3/16
assert diam < budget
print("mean-only excess cap (percent)",100*diam/(1-diam))
assert diam/(1-diam) < A(".0091")
delta = A(".009")
noisy = mass*(3/16+2*delta)
assert noisy < budget
print("mean sensor error as fraction of cap",delta,
      "excess cap (percent)",100*noisy/(1-noisy))
assert mass*(3/16+1/A(64)) < budget

# Hot-minus-cold threshold contrast. Compare the two trajectories first
# at the shorter root, then lengthen only the cold pulse.
rlo, rhi = b.c.decay(z), b.c.decay(y)
mlo, mhi = b.c.mode(y,d,b.b), b.c.mode(z,d,b.b)
v = 3*q*pmax
assert rlo > v
lower = km*slope*a*mlo*prior.mean_decay(rhi*L1) / (
    kp*A(".2955")*(F+3*(A(".00002")+q*pmax*L1*A(".76"))))
upper = kp*A("2.95")*a*mhi*prior.mean_decay((rlo-v)*L0)/(km*A(".294")*F)
print("single cosine coefficients",lower,upper)
# Bound higher odd modes relative to the first for constant initial data.
def tail(x):
    return (-8*x).exp()/(1-(-16*x).exp())
def flat_lo(start,end):
    return lower*(4/pi)*(1-tail(rhi*tau*start))*(-rhi*tau*end).exp()
def flat_hi(start):
    return upper*(4/pi)*(1+tail(rlo*tau*start))*(-rlo*tau*start).exp()

for j in (".40",".50",".60",".65",".70",".75",".80",".85",".90",".95","1.0","1.05","1.1","1.15"):
    x=A(j)
    print(j,"flat cap lower/upper (percent)",100*flat_lo(x,x),100*flat_hi(x))
assert lower*(-rhi*tau*A(".50")).exp() > rho
for j in range(50,88):
    assert flat_lo(A(j)/100,A(j+1)/100) > rho
assert flat_hi(A("1.07")) < rho
assert lower*A(".00898")/a*(-rhi*tau*A(".63")).exp() > rho
assert upper*A(".00898")/a*(-rlo*tau*A(".83")).exp() < rho
assert a*b.pi*1000/b.w0 < A("1.8")
print("full class: d=1 through 0.88, d=0 from 1.07")
print("two cosines: d=1 through 0.63, d=0 from 0.83")
print("PASS")

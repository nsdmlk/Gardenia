"""Arb checks for the inequalities in README_RU.md. Geometry mm, time ms."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'audit-02-12'))
import certificate as c

if not __debug__:
    raise RuntimeError("Assertions required")
A, pi, root, F0 = c.A, c.PI, c.ROOT, c.F
c.dynamics()  # standard binary-command estimates
lo, hi = A('16.50'), A('16.54')
w = lo.union(hi)
u = A('16.50698516').union(A('16.50698517'))
w0 = u + A('.003')
d, b, amp, eps = A(30), A(5), A('.009'), A('.0006')
p, P, dt = A('.095'), A('1.9'), A('.01')
q = c.q(d)/1000
lam = c.decay(w0)
e = (lam*dt).exp()
assert (1+2*eps)*e > eps*(81*e**9+625*e**25)
assert 9*pi*e/w0 < A('1.8')
assert 10*eps < A('.03562')
rs = A('1.9') / A(6).sqrt()
h = rs**2 / A('1021.7582426484306')
pref = h*64*A('1e-7')*pi*root*110200/(rs*A('5.51')/(A('1.5')*A('6.2')))
a1, a2, a3 = (rs/100)**2, 28*(rs/50)**2, (A('.015')*rs)**2
drive, slope = (rs/A('6.2')).sqrt()/2, 1/(A('2.44')*A('1.9')**2)


def fp(x):
    y = x/1000
    return h/1000*(-slope + drive*((a1-y*y)/(y*y+a1)**2
                        + (a2-y*y)/(y*y+a2)**2 + 3*a3/y**4))


def speed(x):
    y = x/1000
    return h*(-3/rs-y*slope+drive*(y/(y*y+a1)+y/(y*y+a2)-a3/y**3))


for i in range(20, 330):
    assert fp(A(i).union(A(i+1))/20) > 0
for i in range(1654, 5900):
    segment = A(i).union(A(i+1))/100
    if i < 5800:
        assert speed(segment) > 0
    else:
        assert fp(segment) < 0
assert speed(A(58)) > 0 > speed(A(59))
k = 1000*pref*(-(b/d)**2).exp()*(A('.102')/w+A('.07')/d-A('.021')*w/d**2)
kp = 1000*pref*(-(b/d)**2).exp()*(-A('.102')/w**2-A('.021')/d**2)
k0, k1, r = A('.0397'), A('.0398'), A('.00041')
assert k0 < k < k1 and A('-.004') < kp < 0 and A('.00035') < fp(w) < r
assert c.overlap(lo, d, b) > A('.294') and hi/(d*root) < A('.312')
assert q < A('.083') and c.decay(hi) > A('3.6')
assert 800*(A('.08')-A('.08').exp()).exp() > 293
assert 800/A(1).exp() < 295
assert amp+3*dt*p*q < A('.01')
energy = 3*dt*p+P*A('.20')
assert amp+energy*q < A('.041')
growth = A('1.023')
assert (52*r+A('.004')*energy*A('.312')/F0).exp() < growth
assert u+A('.003')*growth < hi
assert w0-growth*k1*energy*A('.312')/F0 > lo
assert A('.003')*((r*A('1.308')).exp()-1)+growth*k1*2*dt*p*A('.312')/F0 < A('.00005')
short = 3*dt*p+P*A('.08')
assert amp+q*short < A('.022')
assert growth*k1*short*A('.312')*(1+3*A('.022')/F0) < A('.003')
tail = A('1.21')*A('-42.56').exp()
assert tail < A('1e-18') and growth*k1*energy*A('.312')/F0*tail < A('1e-19')
assert k0*P*A('.20')*A('.294')*(1-tail) > A('.003')*growth
assert (amp+q*energy)*(3*q*energy).exp() < A('.05')
feedback = A('1.5')
assert (100*F0+295*A('.05'))/(d*root) < feedback
mass = amp*eps*w0*A(19).sqrt()/(d*root)
increase = (3*q*3*dt*p).exp()
error = mass*(increase+294*(increase-1))+294*amp*eps*10*A('.00005')/(d*root)
assert error < A('1e-5')
late = 295*mass*(3*q*energy-A('3.6')*(48-A('1.308'))).exp()*4/pi
assert late < A('1e-70')
modes = [(n, j*c.mode(w0, d, b, n)) for n, j in [(1, 2), (3, 3), (5, -5)]]
assert modes[0][1] > 0 and modes[1][1] < 0 and modes[2][1] < 0
assert sum(v for n, v in modes) > 0
direct = A(0)
for t in [A(0), A('1.298')]:
    avg = 294*amp*eps*sum(v*(-lam*n*n*t).exp()*(-(-lam*n*n*dt).expm1())/(lam*n*n*dt)
                          for n, v in modes)
    print("linear mean (pp)", avg)
    if t > 0:
        assert 0 < avg < A('.000006')
    direct += p*dt*avg
loss = 2*p*dt*error + energy*late
factor = growth*k1/(100*F0)
loop = factor*feedback*energy
assert loop < A('.0004')
E = factor*(direct+loss)/(1-loop)
lower = k0*(1-tail)*direct/(100*F0) - factor*loss - loop*E
noise = A('.95')/2*((direct/(p*dt))+error+feedback*E+late)
print("direct-error budget (pp)", error)
print("half max observed contrast upper bound (pp)", noise)
print("width separation bounds (pm)", lower*10**9, E*10**9)
assert noise < A('.00009')
assert lower*10**9 > A('.08') and E*10**9 < A('.12')
ratio = k0*(1-tail)/(growth*k1) - A('.0004')/(1-A('.0004'))
smin = ratio*growth*k1*P*A('.294')
smax = growth*k1*P*A('.312')*(1+3*A('.041')/F0)/(1-loop)
assert A('.022') < smin < smax < A('.030')
print("time gap bounds (ps)", lower/smax*10**9, E/smin*10**9)
assert lower/smax*10**9 > A('3.04') and E/smin*10**9 < A('5.07')
assert 4*noise/A('.95') < A('.001')*A('.43')
assert (direct/(p*dt)-A('.000006')-error-feedback*E) > A('.00015')
assert (A('6e-11')+A('1e-19'))*(r*40000).exp() < A('.001')
# Uniform upper bound for the full class with identical mean and peak.
mass_all = amp*hi/(4*d*root)
early_all = 295*mass_all*increase
dec = 4/pi*(-A('3.6')*A('1.288')).exp()
late_all = 295*mass_all*(3*q*energy-A('3.6')*(48-A('1.308'))).exp()*4/pi
E_all = factor*(p*dt*early_all*(1+dec)+energy*late_all)/(1-loop)
print("all shapes: upper bounds (nm, ns)", E_all*10**6, E_all/smin*10**6)
assert E_all*10**6 < A('.13') and E_all/smin*10**6 < 6
# Contrast of two powers at one fixed profile. Allow +/-1% on main pulse.
larger = 3*dt*p+P*A('1.01')*A('.20')
assert amp+larger*q < A('.042')
assert (52*r+A('.004')*larger*A('.312')/F0).exp() < growth
assert w0-growth*k1*larger*A('.312')/F0 > lo
assert (amp+q*larger)*(3*q*larger).exp() < A('.05')
assert factor*feedback*larger < A('.0004')
assert growth*k1*larger*A('.312')/F0*tail < A('1e-19')
# Positive direct source difference has the same sign at all times.
power_margin = ratio*growth*k1*P*A('.01')*A('.08')*A('.294')
print("one percent power effect lower bound (nm)", power_margin*10**6)
assert power_margin*10**6 > 17
print("PASS")

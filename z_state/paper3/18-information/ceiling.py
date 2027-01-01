from lower import *
# Fast admissible pair, both stationary beams with the same gain. Units SI.
tau=Z**2/(pi**2*D('.4'))
amp=D('.0072')
P=D('.095')*q*L*(F+D('.03'))/(D('.030')*sq(pi))
assert P<D('.000052')
sig=D('.015')/sq(8*I.ln(D(2)))
beta=Z*2/pi/(sig*sq(2*pi))
for b in [D(1),beta]:
    energy=(b*amp*sq(tau/2)+3*P*sq(L+8*tau/pi**2))**2
    print('PSF factor, energy ceiling, d, bandwidth Hz',*[float(x.mid) for x in [b,energy,sq(300000000*energy),D('3.28970')**2/energy]])
# Absorption contrast difference upper. Width contribution over the pair
# from initial +3 um, all times in [U+2.887,U+3.062] um above U.
assert 3*E(D('.00041')*49)<D('3.062')
Werr=D('.000000176')
scale=100*D('.95')/(D('.030')*sq(pi))
S0=scale*(F*Werr+D('2.944')*Z*(amp*2/pi+P))
S1=scale*(F*Werr+D('2.944')*Z*(P+4/pi*(amp+3*P)*E(-D('.00599')/tau)))
gap=D('.875')*S0+D('1.125')*S1
print('P,tau,S0,S1,gap,eps',*[float(x.b) for x in [P,tau,S0,S1,gap,gap/4]])
assert gap<D('.4')

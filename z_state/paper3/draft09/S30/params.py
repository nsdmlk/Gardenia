from ivmodel import *
value=kb/(d*d*I.sqrt(pi))
constant=int(float(value.a)*10**12)*1000-1000
assert 0<D(constant)/10**15<value
print("prefactor in 1e-15 m/s",constant)

"""Interval check of the sign-changing counterexample; enclose integrands on each whole cell."""
from mpmath import iv as I
I.dps=30
n=2048
a=I.mpf('.05')
M0=M1=I.mpf('0')
beta=(I.mpf('.1247')/I.mpf('.03808'))**2
for i in range(n):
 x=I.mpf([i,i+1])/n
 y=I.cos(I.pi*x/2)
 h=16*y*(1-y*y)*(5*y*y-2)
 v=I.exp(-beta*x*x)*h/n
 M0=M0+v
 M1=M1+y*v
z=a*M1/M0
print('M0',M0,'M1',M1,'turn',z)
assert M0>0 and I.mpf('.044')<z and z<I.mpf('.048')
der=a*(I.pi/2)**2*I.mpf('1.154')
assert 2*beta>21 and der*12*(I.exp(I.mpf('.6'))-1)<2 and der*8<2
assert 64*a*a*2<1
assert I.mpf('.001')*(2+81*I.exp(I.mpf('.08'))+625*I.exp(I.mpf('.24')))<I.mpf('.885')
print('PASS')


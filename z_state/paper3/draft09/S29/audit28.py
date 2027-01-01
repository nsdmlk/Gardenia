"""Separate high-precision checks for the S28 sign and the signed edge.
These checks do not replace the infinite-rank argument."""
import mpmath as m
m.mp.dps=48
pi=m.pi; d=m.mpf('.01904'); width=m.mpf('.1247')
def c(n,x):return m.cos(n*pi*x/2)
p=[(3,9),(5,5),(7,-14)]
h=lambda x:sum(v*c(n,x) for n,v in p)
assert h(0)==0 and abs(m.quad(h,[0,1]))<m.mpf('1e-40')
assert abs(m.quad(lambda x:h(x)*c(1,x),[0,1]))<m.mpf('1e-40')
def integ(x):
 b=width/(d*m.sqrt(pi))*m.exp(-(width*x/(2*d))**2)
 def val(s):return 1-m.exp(-m.exp(8*m.mpf('.05')*(c(1,x)+s*m.mpf('.0001')*h(x))))
 return c(1,x)*b*(val(1)-val(-1))
z=m.quad(integ,[0,.25,.5,.75,1])
print('quadratic example, integral',z)
assert m.mpf('.000149')<z<m.mpf('.000155')
# When E=0 and omega=1-2x, g is proportional to (1-x)*sqrt(1+a*c1).
# With this normalization -g'(0)=sqrt(1+a).
a=m.mpf('.05')
for n in [5,21,61]:
 k=pi*n/2
 val=k*k*m.quad(lambda x:(1-x)*m.sqrt(1+a*c(1,x))*m.cos(k*x),[m.mpf(j)/n for j in range(n+1)])
 print('odd n',n,'scaled edge moment',val,'limit',m.sqrt(1+a))
assert abs(val-m.sqrt(1+a))<m.mpf('.002')
print('PASS')

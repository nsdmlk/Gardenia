"""S31. Decimal endpoints; standard library only. No binary floating point.
Correct rounding of Decimal.exp, ln, sqrt to nearest -> widen one ulp each way.
All basic operations use directed contexts, including negation (copy_negate).
"""
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN
from math import isqrt
digits=42
dn=Context(prec=digits,rounding=ROUND_FLOOR)
up=Context(prec=digits,rounding=ROUND_CEILING)
ne=Context(prec=digits,rounding=ROUND_HALF_EVEN)
def point(z):
 assert isinstance(z,(D,str,int))
 return D(z)
def box(x):return x if isinstance(x,I) else I(x)
class I:
 __slots__=('l','h')
 def __init__(self,a,b=None):
  self.l=point(a);self.h=self.l if b is None else point(b)
  assert self.l<=self.h
 def __repr__(self):return '['+str(self.l)+','+str(self.h)+']'
 def __neg__(a):return I(a.h.copy_negate(),a.l.copy_negate())
 def __add__(a,b):
  b=box(b);return I(dn.add(a.l,b.l),up.add(a.h,b.h))
 __radd__=__add__
 def __sub__(a,b):return a+-box(b)
 def __rsub__(a,b):return box(b)+-a
 def __mul__(a,b):
  b=box(b)
  if a.l>=0 and b.l>=0:return I(dn.multiply(a.l,b.l),up.multiply(a.h,b.h))
  return I(min(dn.multiply(x,y) for x in (a.l,a.h) for y in (b.l,b.h)),
           max(up.multiply(x,y) for x in (a.l,a.h) for y in (b.l,b.h)))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=box(b);assert b.l>0
  return a*I(dn.divide(D(1),b.h),up.divide(D(1),b.l))
 def __rtruediv__(a,b):return box(b)/a
 def __pow__(a,n):
  assert type(n)==int and n>=0
  z=I(1)
  for j in range(n):z=z*a
  return z
 def __lt__(a,b):return a.h<box(b).l
 def __gt__(a,b):return a.l>box(b).h
 def __abs__(a):
  if a.l>=0:return a
  if a.h<=0:return -a
  return I(0,max(a.l.copy_abs(),a.h))
 def lift(a,fn):
  return I(ne.next_minus(fn(a.l)),ne.next_plus(fn(a.h)))
 def sqrt(a):return a.lift(ne.sqrt)
 def exp(a):return a.lift(ne.exp)
 def ln(a):return a.lift(ne.ln)
def atan_inv(k):
 # Alternating series, an even number of terms gives a lower bound.
 v=I(0)
 for j in range(40):v+=I((-1)**j)/((2*j+1)*k**(2*j+1))
 return I(v.l,(v+I(1)/(81*k**81)).h)
pi=16*atan_inv(5)-4*atan_inv(239)
assert '3.1415926535897932384626433832795028841'<pi<'3.1415926535897932384626433832795028843'
if __name__=='__main__':
 from fractions import Fraction as Q
 for i in range(-4,5):
  for j in range(i,5):
   for k in range(-4,5):
    for h in range(k,5):
     a=I(i,j)/7;b=I(k,h)/9
     z=a*b
     assert all(Q(z.l)<=Q(x*y,63)<=Q(z.h) for x in (i,j) for y in (k,h))
     if k>0:
      z=a/b
      assert all(Q(z.l)<=Q(x*9,y*7)<=Q(z.h) for x in (i,j) for y in (k,h))
 print('Directed endpoint checks passed; pi',pi)

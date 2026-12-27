"""Conservative lower certificate. Python >=3.10. exp via alternating rational bounds."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache
import numpy as np
# 3.14159 < pi < 22/7. Alternating lower sum for integral exp(-z^2).
x=Q(115)*7/(22*Q('19.04'))
a=2*sum((-1)**k*x**(2*k+1)/(factorial(k)*(2*k+1)) for k in range(26))/Q('1.77282')
assert Q('1.77282')**2>Q(22,7)
C=Q('1.282')
assert 4/(Q('3.14159')*a)<C
# Bound exp(-x), x in [0,256]. Series at x/256 and eight squarings.
J=10**21
@lru_cache(None)
def ex(x):
 assert 0<=x<=256
 y=x/256
 term=t=Q(1)
 for j in range(1,19):
  term=-term*y/j;t+=term
 lo=(t-term*y/19)*J//1;hi=t*J//1+1
 for j in range(8):
  lo=lo*lo//J;hi=(hi*hi+J-1)//J
 return Q(lo,J),Q(hi,J)
def f(x):
 l,h=ex(x)
 return 1-ex(1/h)[1],1-ex(1/l)[0]
K=10**8
N=512
steps=12*1247**2*1000//1250**2
def S(i):
 if i==0:return K
 z=Q(i,1000)
 upper=C*ex(z)[1]+2*ex(9*z)[1]/(1-ex(16*z)[1])
 return min(K,(K*upper)//1+1)
surv=np.minimum.accumulate([S(j) for j in range(steps+1)]).astype(np.int64)
mass=surv[:-1]-surv[1:]
assert min(mass)>=0 and sum(mass)<=K
vals=[f(Q(j,N)) for j in range(4*N+1)]
lo=np.array([int(l*K) for l,h in vals],dtype=np.int64)
hi=np.array([int(h*K)+1 for l,h in vals[1:]]+[K],dtype=np.int64)
ind=np.arange(4*N+1,dtype=np.int64)
rat=np.zeros(steps+1,dtype=np.int64)
all_c=[];c=0
for k in range(steps+1):
 old=c
 c=int(mass[:k]@rat[:k][::-1])//K
 all_c.append(c);assert old<=c<K
 i,r=np.divmod(ind*c,K)
 # concavity gives a lower chord for F(c*j/N)
 num=((K-r)*lo[i]+r*lo[i+1])//K
 rat[k]=min(int(np.min(num*K//hi)),K)
 assert k==0 or rat[k]>=rat[k-1]
np.savetxt('conservative.csv',np.c_[np.arange(steps+1)*1250**2/(1247**2*1000),np.array(all_c)/K],delimiter=',',header='ms,c',comments='')
for ms in range(1,13):print(ms,all_c[ms*1247**2*1000//1250**2])
print('a lower',float(a),'C',float(C),'steps',steps,'c_numerator',c,'denominator',K)
assert all_c[1990]>=67000000



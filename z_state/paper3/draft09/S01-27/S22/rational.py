# Independent rational check of the fluence formula, given the k and f bounds.
from fractions import Fraction as D
from math import factorial
def exp_hi(x):
 assert 0<x<1
 return sum(x**i/factorial(i) for i in range(13))+x**13/factorial(13)/(1-x/14)
u,Z,q,L,F=map(D,['.01650698506','.016539','4.365363490834583','2.944','.63212055'])
assert sum(D((-1)**(i+1),factorial(i)) for i in range(1,15))>F
R=D('.052')*D('.41')*(Z-u)
a=D('.9')*Z
for d,k,l,goal in [('.016','.0396','.0464',1467),('.01904','.0447','.0448',1100)]:
 x=u*u/(12*D(d)**2)
 beta=1-x+x*x/2-x**3/6
 P=(D('.000030')+R)/(D(k)*D('1.01')*beta*(1-D('1e-12')))
 Y=D('1.01')*q/u*P
 b=D('.99')*L*(a*Z/(2*u)+(Z-u)*Y/u+(a+Y)*(D('.000030')+2*R)/u)
 s=F*(D('.02')*beta-D('.99')*(Z-u)/u)
 v=D('.99')*L*q/u
 assert b>s>0
 val=D(l)/F*(b*(exp_hi(v*P)-1)/v-s*P)*10**9+D('.1')
 assert val<goal
 print(d,float(val),'<',goal,'nm')

from model import *
from functools import lru_cache
E=I.exp; sqrt=I.sqrt; log=I.ln
u=D('.01650698506'); Uhi=u+D('1.1e-10'); Z=D('.016539')
us=D('1e-6'); p0=D('1.98'); pm=p0*D('.99'); pp=p0*D('1.01')
Q=q/d/sqrt(pi); F=1-E(-D(1)); L=D('2.944')
assert 8/E(D(1))<L
strip=iv('.01650698506','.016539')
assert f(u+D('1e-10'))<0<f(Uhi) and D('.35')<fp(strip)<D('.41')
assert D('.0447')<K(strip)<D('.0448')
assert Uhi+30*us*E(D('.41')*D('.052'))<Z
def show(title,*args):
 print(title,*[format(float(v.mid),'.11g') for v in args])
def beta(w):
 y=w/(2*d)
 return 2*y/sqrt(pi)*sum((-y*y)**j/(factorial(j)*(2*j+1)) for j in range(14))+iv('-1e-18','1e-18')
assert (Z/(2*d))**28/factorial(14)<D('1e-18')
# lower free speed below U. Covers launch at U-0.1 nm
assert fp(iv('.0164','.016507'))>D('.35')
wait=log((Uhi-D('.0164'))/D('1e-10'))/D('.35')
for i in range(1010,16401,10):
 wait+=10*us/(-f(i*us))
show('suppression time upper s plus 4ms',wait)
assert wait<D('59.9')

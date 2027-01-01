from lower import *
from functools import lru_cache
P0=pmax*q*L/(D('.016')*sq(pi))*(F+D('.03'))
cold=D('.0001')+P0/2
@lru_cache(None)
def integral(width,delta,cosine,n):
    sigma=D(width)/sq(8*I.ln(D(2)))
    h=(u if cosine else Z)*500
    total=D(0)
    for i in range(n):
        x=h*v(i,i+1)/n
        total+=sum(E(-((x+s*delta)/sigma)**2/2) for s in [-1,1])*(I.cos(pi*x/(2*h)) if cosine else 1)
    return total*h/n/(sigma*sq(2*pi))
def cert(w,e,d,c='.4',n=256):
    central=D('.0072')*rr(rate(D(c),u)*D('.01'))*integral(w,e,True,n).a
    side=(D('.009')+P0/2)*(integral(w,d-e,False,n).b+integral(w,d,False,n).b)/2
    H=central-side
    err=D('2e-6')*d*d/2+2*(D('1e-4')*D('1.2')+D('.00005'))
    return [central,side,H,cold,(H+cold)/2,(H-cold-2*err)/4]
if __name__=='__main__':
 for w,e in [(4,4),(10,4),(15,2),(15,4),(15,6),(20,4)]:
    for d in [15,20,25,30]:
        print(w,e,d,*[round(float(x.mid)*1e6,3) for x in cert(w,e,d)],flush=True)
 for n in [64,128,256,512]:
    for c in ['.4','.08']:
        print(n,c,*[round(float(x.mid)*1e6,3) for x in cert(15,4,25,c,n)],flush=True)

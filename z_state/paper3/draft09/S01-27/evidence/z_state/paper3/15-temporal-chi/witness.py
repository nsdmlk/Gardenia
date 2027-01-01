"""True D enclosed via fixed physical sub/super layers, SI temperatures."""
from lower import *
from functools import lru_cache
@lru_cache(None)
def coeff(wi,d,b,N):
    w=D(wi)/10**12
    z=w*500/d;y=b/d
    assert z+abs(y)<D('.83')
    co=[sum((-1)**j*comb(2*j,2*i)*z**(2*i)*y**(2*(j-i))/factorial(j) for j in range(i,15)) for i in range(15)]
    err=v(-1,1)*D('.83')**30/factorial(15)
    return [sum(a*b for a,b in zip(row,co))+err for row in mats[N]]
mats={n:[moments(i) for i in range(n)] for n in [30,60,120]}
def signal(chi,hot,path,N,x):
    chi=v(*chi) if isinstance(chi,tuple) else D(str(chi))
    T=list(map(D,["0",str(x),".048"]))
    count=len(T);r=T[-2]/T[-1]
    assert path=="static"
    assert hot or A+count*L*pmax*q/((D(".030") if path=="static" else D(".016"))*sq(pi))<D(".0005")
    def dl(j):return T[j]*1000
    ds,bs,gs=[],[],[]
    for i in range(count):
        t=dl(i)
        if path=='static': d,b,a=D(30),D(5),D('.95')
        elif path=='sweep' and hot:d,b,a=D(16),(t*D('.025')-D('.6') if hot else D(0)),D(1)
        elif path=='sweep':d,b,a=16+t*D('.025'),D('3.98')+t*D('.02125'),D('1.05')-t*D('.001')
        elif hot:d,b,a=D(30),5-t*D('.025'),D('.95')
        else:d,b,a=16+t*D('.025'),D('3.98')+t*D('.02125'),D('1.05')-t*D('.001')
        ds.append(d);bs.append(b);gs.append(a)
    powr=[D('.095')]*count
    if path=='moving':powr=[p,pmax,p] if hot else [pmax,p,pmax]
    A0=D('.009') if hot else A
    def at(wi,upper):
        w=D(wi)/10**12
        slope=D('2.944') if upper else (D('2.9398') if hot else D('2.943'))
        src=F+(D('.03') if hot else D('.0015')) if upper else F
        lam=[4*chi*((i+D('.5'))*pi)**2/w**2 for i in range(N)]
        R=[hull(rr(a.b*L),rr(a.a*L)) for a in lam]
        vec=[coeff(wi,d,b,N) for d,b in zip(ds,bs)]
        result=[]
        for i in range(count):
            scale=D('.1')/chi if i==2 else D(1)
            ls=[l*scale for l in lam]
            Ri=[rr(l*L) for l in ls]
            add=(scale-1)*(T[i]-T[1]-L)
            val=A0*vec[i][0]*Ri[0]*E(-lam[0]*(T[i]+add))
            for j in range(i+1):
                if j==i:
                    tail=2*w*w/(4*chi*scale*pi**4*3*(N-D('.5'))**3)
                    s=2*sum(a*a*hull((1-rr(l.b*L))/l.b,(1-rr(l.a*L))/l.a) for a,g,l in zip(vec[i],Ri,ls))+hull(D(0),tail)
                else:
                    dt=T[i]-T[j]-L+add
                    s=2*L*sum(vec[i][k]*vec[j][k]*R[k]*Ri[k]*E(-lam[k]*dt) for k in range(N))
                    s+=v(-1,1)*L*E(-4*chi*((N+D('.5'))*pi)**2/w**2*dt)
                assert s>0
                val+=s*powr[j]*q*1000/(ds[j]*sq(pi))*src
            result.append(100*gs[i]*(F*B(w,ds[i],bs[i])+slope*val*w*1000/(ds[i]*sq(pi))))
        return result
    assert 3*E(D('.00041')*49)<D('3.062')
    a=at(16509872160,False);b=at(16510047170,True)
    return sum(g*hull(l,h) for l,h,g in zip(a,b,[1-r,-D(1),r]))
def show(Y):return tuple(round(float(t),9) for t in (Y.a,Y.b))

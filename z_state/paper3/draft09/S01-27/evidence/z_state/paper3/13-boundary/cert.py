"""Gardenia 13. Run with python3, mpmath, assertions enabled."""
from mpmath import iv as I
from math import comb,factorial
from itertools import product
from functools import lru_cache
I.dps=50
D=I.mpf;E=I.exp;pi=I.pi;sq=I.sqrt
def v(a,b):return D([str(a),str(b)])
def hull(l,h):return D([l.a,h.b])
F=1-E(-D(1))
def erf(x):
    assert 0<=x<1
    term=x; total=x
    for j in range(1,22):
        term=-term*x*x/j
        total+=term/(2*j+1)
    return 2/sq(pi)*(total+v(0,1)*(-term*x*x/22)/45)
def B(W,d,b):
    def calc(w):return (erf((w*500+b)/d)+erf((w*500-b)/d))/2
    return hull(calc(W.a),calc(W.b))
rs=D('1.9')/sq(6);h=rs*rs/D('1021.7582426484306')
coef=h*16/pi*4*pi*D('1e-7')*pi**D('1.5')*110200/(rs*D('5.51')/(D('1.5')*D('6.2')))
def K(w,d):
    return coef*(D('.102')/w+D('.07')/d-D('.021')*w/d**2)
a=(rs/100)**2;b=28*(rs/50)**2
def fp(w):
    return h*(-1/(D('2.44')*D('1.9')**2)+sq(rs/D('6.2'))/2*((a-w**2)/(w**2+a)**2+(b-w**2)/(w**2+b)**2+3*(D('.015')*rs)**2/w**4))
U=v('.01650698516','.01650698517')
W=v('.01650698516','.016539')
assert D('.35')<fp(W)<D('.41')
L=D('.00001');A=D('.00002');P=v('.09025','.09975');p=D('.09025');pmax=D('.09975')
T=[D(0),D('.0014'),D('.048')];r=D(7)/240
q=D('4.365363490834583')
assert A+3*L*pmax*q/(D('.016')*sq(pi))<D('.0005')
assert 8*E(D('.004'))*E(-E(D('.004')))>D('2.943')
assert 8/E(D(1))<D('2.944')
Fplus=F+D('.0015')
assert D('1.21')*E(-15200*D('.00139'))<D('1e-8')
assert 15200*88400*L**2/2<D('.068')
assert 30*(E(D('.41')*D('.04801'))-1)<D('.60')
assert 3*D('.05')*L*pmax*D('.536')*Fplus/F*10**6<D('.085')
def values(pair):
    x,y=map(D,pair);return [x,x+(y-x)*r,y]
N=60
def moments(n):
    k=pi*(n+D('.5'));s=(-1)**n/k
    m=[s]
    for j in range(2,29,2):m.append(s-j*(j-1)*m[-1]/(k*k))
    return m
M=[moments(n) for n in range(N)]
def fourier(w,d,b):
    # Taylor to degree 28. Even powers only after symmetrization.
    z=w*500/d;y=b/d
    assert z+abs(y)<D('.83')
    co=[sum((-1)**j*comb(2*j,2*i)*z**(2*i)*y**(2*(j-i))/factorial(j) for j in range(i,15)) for i in range(15)]
    err=v(-1,1)*D('.83')**30/factorial(15)
    return [sum(a*b for a,b in zip(row,co))+err for row in M]
@lru_cache(None)
def kernel(width):
    w=D(width)/10**12
    lam=[D('.4')*((i+D('.5'))*pi)**2/w**2 for i in range(N)]
    R=[(1-E(-l*L))/(l*L) for l in lam]
    return w,lam,R
@lru_cache(None)
def heats(width,dp,bp):
    w,lam,R=kernel(width)
    ds=values(dp);bs=values(bp)
    vec=[fourier(w,d,b) for d,b in zip(ds,bs)]
    tail=2*w*w/(D('.4')*pi**4*3*(N-D('.5'))**3)
    results=[]
    for i in range(3):
        Y=[A*vec[i][0]*R[0]*E(-lam[0]*T[i])]
        for j in range(i+1):
            if j==i:
                s=2*sum(a*a*(1-g)/l for a,g,l in zip(vec[i],R,lam))+hull(D(0),tail)
            elif i==2:
                # t>=46 ms: first-mode bound on cooling of a constant source
                s=hull(D(0),L*4/pi*E(-lam[0]*(T[i]-T[j]-L)))
            else:
                dt=T[i]-T[j]-L
                s=2*L*sum(vec[i][k]*vec[j][k]*R[k]**2*E(-lam[k]*dt) for k in range(4))
                s+=v(-1,1)*L*E(-lam[4]*dt)
            Y.append(q*1000/(ds[j]*sq(pi))*s)
        results.append([100*w*1000/(ds[i]*sq(pi))*s for s in Y])
    return results
assert 100*F*D('2.1')*D('.83')/(16**2*sq(pi))<D('.25')
def vertices(l,h,s):
    return [(l,l),(l,l+s),(l+s,l),(h,h),(h,h-s),(h-s,h)]
Ds=vertices(16000,30000,1200);Bs=vertices(-5000,5000,1200);Gs=vertices(950,1050,48)
def scaled(pair):return tuple(str(j//1000)+'.'+str(j%1000).zfill(3) if j>=0 else '-'+str(abs(j)//1000)+'.'+str(abs(j)%1000).zfill(3) for j in pair)
def geom(dp,bp,offset,end):
    ds=values(dp);bs=values(bp)
    w0=U+v(offset,end)/10**6
    low=16506985160+offset*10**6-85000
    high=16506985170+end*10**6+600000
    slab=v(low,high)/10**12
    m=fp(hull(U,slab))
    speed=m*(v(offset,end)+v('-.085','.60'))/10**6
    losses=[]
    for d,b0 in zip(ds,bs):
        B0=B(slab,d,b0)
        kk=K(slab,d/1000)
        assert B0<D('.536') and D('.039')<kk<D('.05')
        losses.append(kk*E(-(b0/d)**2)*P*B0*hull(D(1),Fplus/F)*L)
    bg=[]
    for i,t in enumerate(T):
        mass=sum(losses[:i])*v('.99999999','1')+losses[i]*v(0,'.068')
        mass+=v(-1,1)*D('1e-14')
        delta=speed*hull(t,t+L)-mass
        d=ds[i];b0=bs[i]
        derivative=sum(E(-((slab*500+s*b0)/d)**2) for s in [-1,1])*500/(d*sq(pi))
        bg.append([100*F*(B(pt,d,b0)+derivative*delta) for pt in [w0.a,w0.b]])
    left=heats(low,dp,bp);right=heats(high,dp,bp)
    return bg,(w0.b-w0.a)*1000,[[hull(l*D('2.943'),u*D('2.944')) for l,u in zip(x,y)] for x,y in zip(left,right)]
def score(data,g,fixed=False):
    bg,width,thermal=data
    weights=[a*b for a,b in zip(values(scaled(g)),[1-r,-D(1),r])]
    endpoints=[sum(w*(b[i]+th[0]) for w,b,th in zip(weights,bg,thermal)) for i in (0,1)]
    base=hull(min(x.a for x in endpoints),max(x.b for x in endpoints))+v(-1,1)*D('.25')*width**2/8
    powers=[pmax,p,pmax] if fixed else [P]*3
    for j in range(3):
        term=sum(weights[i]*thermal[i][j+1]*hull(F,Fplus) for i in range(j,3))
        base+=term*powers[j]
    return base
if __name__=='__main__':
 for offset in (3,12,21):
    best=-1
    for d,b0 in product(Ds,Bs[:3]):
        data=geom(scaled(d),scaled(b0),offset,offset+9)
        for g in Gs:
            result=score(data,g)
            if result.b>best: best=result.b;pt=(d,b0,g)
    print(offset,'upper',best,pt,flush=True)
    candidate=score(geom(scaled(Ds[1]),scaled((3980,5000)),offset,offset+9),Gs[4],True)
    print(offset,'edge',candidate,flush=True)
    assert best<D(".009878") and candidate>D(".009925")

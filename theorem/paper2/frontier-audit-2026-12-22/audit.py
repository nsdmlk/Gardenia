"""Independent audit of source data. Python 3.10+ and numpy. No repo imports."""
from fractions import Fraction as Q
from itertools import permutations,combinations
from math import lcm
import numpy as np
if not __debug__:raise RuntimeError('run without -O')

def small(r,t):
    h=1+r; v=h+2*r*t; f=h+r+t; g=r+t
    x=[[0,g,v,v],[f,0,1+r*t,r+r*t],[h,f,0,0],[h,g,v,0],[h,g,v,0]]
    s=[[1,r,r,1],[t,t,r*t,r*t],[r,1,1,r],[r,r,1,r],[r,r,r,1]]
    d={(i,j):max([Q(0)]+[Q(a-b,c+z) for a,b,c,z in zip(x[i],x[j],s[i],s[j])])
          for i in range(5) for j in range(5)}
    assert max(min(d[i,j],d[j,i]) for i,j in d)==1
    e=min(max(d[i,j] for i,j in combinations(p,2)) for p in permutations(range(5)) if p.index(3)<p.index(4))
    assert e==min(f/(1+t),v/2)
    return e

def check(u,arcs,hard,mark,expected):
    n=len(u)
    assert len(arcs)==n*(n-1)//2 and all((b,a) not in arcs for a,b in arcs)
    assert set(mark)|set(hard)<=arcs
    # Simultaneous relaxation from every tail. Each equality to a final distance
    # comes from a walk. The fixed point has the triangle inequalities.
    mask=np.zeros((n,n),dtype=bool)
    for i,j in arcs:mask[i,j]=True
    s=np.tile(np.array(u,dtype=np.int64)*2,(len(mark),1))
    x=np.full_like(s,10**12)
    for q,(b,c) in enumerate(mark):s[q,b]=u[b];s[q,c]=u[c];x[q,b]=0
    assert n*s.max()*2<10**12 and u and min(u)>0
    for _ in range(n):
        y=x.copy()
        for i in range(n):
            nbr=mask[i]
            y[:,i]=np.minimum(y[:,i],s[:,i]+(s[:,nbr]+x[:,nbr]).min(axis=1))
        for a,b in hard:y[:,a]=np.minimum(y[:,a],x[:,b])
        if np.array_equal(x,y):break
        x=y
    else:raise ValueError('no convergence')
    assert x.max()<10**12
    assert all((x[:,a]<=x[:,b]).all() for a,b in hard)
    prices=[Q(int(x[q,c]),int(s[q,c]+s[q,b])) for q,(b,c) in enumerate(mark)]
    w=min(prices)
    print(n,'rows, W =',w,'prices' if n==12 else '', ' '.join(map(str,prices)) if n==12 else '')
    assert w==expected
    hi=np.zeros((n,n),bool);eq=hi.copy();graph=hi.copy()
    assert max(w.numerator,w.denominator)*int(max(x.max(),s.max()))*2<2**62
    for a,b in zip(x,s):
        diff=a[None,:]-a[:,None]
        cost=b[None,:]+b[:,None]
        hi|=diff>cost
        eq|=diff>=cost
        graph|=diff*w.denominator>cost*w.numerator
    assert not (hi&hi.T).any() and (eq&eq.T).any() # P=1
    for a,b in hard:graph[a,b]=True
    pending=list(range(n));order=[]
    while pending:
        good=[i for i in pending if not graph[pending,i].any()]
        if not good:break
        order.extend(good)
        pending=[i for i in pending if i not in good]
    print('P=1. E=W?',not pending,'order' if n==12 else '',order if n==12 else '')
    assert not pending
    if n==12:
        p=list(range(2,12))+[0,1]
        assert not np.tril(graph[np.ix_(p,p)]).any()

def sectors(n,a,H,expected):
    u=[];hard=[];ranks=[];blocks=[]
    for r in range(5):
        blocks.append((len(u),len(u)));u.append(Q(1)); ranks.append(r)
        for i in range(n):
            z=a+(H-2*a)*i/(n-1)
            blocks.append((len(u),len(u)+1));hard.append(blocks[-1])
            u.extend([z,H-z]);ranks.extend([r-1,r+1])
    den=lcm(*(x.denominator for x in u))
    arcs={(i,j) for i in range(len(u)) for j in range(len(u)) if i!=j and ranks[j]+5*(j<i)-ranks[i]<=2}
    marked=[(b,blocks[(i+1)%len(blocks)][0]) for i,(_,b) in enumerate(blocks)]
    check([int(v*den) for v in u],arcs,hard,marked,expected)

if __name__=='__main__':
    assert small(Q(2),Q(5,6))==Q(19,6)
    for r in map(Q,['1','1.01','1.5','2','3','10','100']):
        for i in range(21):small(r,1-(r-1)*i/(40*r))
    print('5 rows: 148 cases x 60 admissible orders OK')
    bits='11111100000 1111100000 111000010 11111110 1111010 111110 11110 1110 111 11 1'.replace(' ','')
    arcs={(i,j) if code=='1' else (j,i) for (i,j),code in zip(combinations(range(12),2),bits,strict=True)}
    check([1000000,1000000,1293096,1258505,1078450,1078450,1078450,1090826,1050381,1050381,1371196,1393410],arcs,
          [(i,i+1) for i in range(0,12,2)],[(i,(i+1)%12) for i in range(1,12,2)],Q(3859267,1146548))
    sectors(8,Q(122,93),Q(258,93),Q(17,5))
    sectors(32,Q(166,125),Q(281,100),Q(148939,43632))

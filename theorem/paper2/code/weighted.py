"""Exact integer comparisons. Python >=3.10, standard library only."""
from fractions import Fraction as F
from itertools import product,permutations,combinations
from random import Random
def solve(x,s,hard=()):
    n=len(x)
    I=range(n)
    a=[[max(F(0),max(F(u-v,p+q) for u,v,p,q in zip(x[i],x[j],s[i],s[j]))) for j in I] for i in I]
    P=max(min(a[i][j],a[j][i]) for i,j in combinations(I,2))
    E=min(max(a[i][j] for i,j in combinations(order,2)) for order in permutations(I) if all(order.index(i)<order.index(j) for i,j in hard))
    return P,E
for k in [1,2,5,10,100,1000000]:
    h=k+1
    x=[[0,2*h,h],[h,0,2*h],[2*h,h,0]]
    s=[[1,1,k],[k,1,1],[1,k,1]]
    p,e=solve(x,s)
    assert (p,e)==(1,k+1)
    xx=[[0,h],[0,h],[h,0],[h,0]]
    ss=[[k,1],[1,k],[1,k],[k,1]]
    pp,ee=solve(xx,ss,[(0,1),(2,3)])
    assert (pp,ee)==(1,F(k+1,2))
    assert solve(xx,ss)[1]==1
    print(k,p,e,pp,ee)
r=Random(292)
for n,d,chains in [(4,2,2),(5,3,2),(5,2,3),(5,4,3),(5,4,5)]:
    h=[(i,i+chains) for i in range(n-chains)]
    for it in range(500):
        x=[[r.randrange(10) for j in range(d)] for i in range(n)]
        for i,j in h:x[j]=[max(u,v) for u,v in zip(x[i],x[j])]
        s=[[r.randint(1,8) for j in range(d)] for i in range(n)]
        K=max(F(max(col),min(col)) for col in zip(*s))
        p,e=solve(x,s,h)
        assert p<=e<=p*((K+1)/2 if min(d,chains)==2 else K+1)
        u=[r.randint(1,40) for i in range(n)]
        v=[r.randint(1,40) for j in range(d)]
        p,e=solve(x,[[a*b for b in v] for a in u],h)
        assert p<=e<=(1 if min(d,chains)==2 else 2)*p
    print(n,d,chains,'1000 tests OK')

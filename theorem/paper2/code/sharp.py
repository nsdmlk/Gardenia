"""Exact verification. Standard library Python 3.10+. No graph criterion used."""
from fractions import Fraction as F
from itertools import combinations,product
from random import Random
from functools import lru_cache
def solve(x,s,chains):
    n=len(x)
    D=[[max(F(0),max(F(v-u,r+t) for v,u,r,t in zip(x[i],x[j],s[i],s[j]))) for j in range(n)] for i in range(n)]
    P=max(min(D[i][j],D[j][i]) for i,j in combinations(range(n),2))
    K=max(F(max(z),min(z)) for z in zip(*s))
    pred=[0]*n
    for chain in chains:
        for i,j in zip(chain,chain[1:]):
            assert all(a<=b for a,b in zip(x[i],x[j]))
            pred[j]=1<<i
    @lru_cache(None)
    def opt(mask):
        if not mask:return F(0)
        left=[i for i in range(n) if mask>>i&1]
        return min(max(opt(mask^(1<<i)),max(D[i][j] for j in left)) for i in left if not pred[i]&mask)
    E=opt((1<<n)-1)
    assert P<=E<=(K+1)*P
    return P,E,K
rng=Random(413)
for k in (1,2,3,10,100,10**6):
    h=k+1
    A=[[0,2*h,h],[h,0,2*h],[2*h,h,0]]
    B=[[1,1,k],[k,1,1],[1,k,1]]
    chains=[[0,1],[2,3],[4,5]]
    p,e,_=solve([v for v in A for _ in range(2)],[v for v in B for _ in range(2)],chains)
    assert (p,e)==(1,h)
    print('K,P,E',k,p,e)
    # strict chains approaching the extremal ratio
    for m in (10,10000):
        p,e,_=solve([[m*z+t for z in v] for v in A for t in range(2)],[v for v in B for _ in range(2)],chains)
        assert e/p>h*(1-2/m)
for k in [3,4,5]:
    best=F(0);raised=0
    for t in range(1000):
        d=rng.randint(3,6)
        chains=[[2*i,2*i+1] for i in range(k)]
        x=[];s=[]
        for i in range(k):
            u=[rng.randrange(21) for _ in range(d)]
            x.extend([u,[v+rng.randrange(4) for v in u]])
            s.extend([[rng.choice([1,1,2,5,10]) for _ in u] for _ in range(2)])
        p,e,K=solve(x,s,chains)
        if e>p:raised+=1
        if p:best=max(best,e/p)
    print('chains, cases, E>P, max E/P:',k,1000,raised,best,flush=True)

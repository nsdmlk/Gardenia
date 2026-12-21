"""Python 3.10+. Costs here are twice the L-infinity correction."""
from itertools import combinations, product, permutations
from collections import Counter
from math import inf
def loss(a,b):
    return max(0,max(x-y for x,y in zip(a,b)))
def direct(rows):
    n=len(rows)
    w=[[loss(a,b) for b in rows] for a in rows]
    pair=max(min(w[i][j],w[j][i]) for i,j in combinations(range(n),2))
    exact=min(max(w[i][j] for i,j in combinations(order,2)) for order in permutations(range(n)))
    assert pair<=exact<=2*pair
    if len(rows[0])==2: assert pair==exact
    return pair,exact
def shortest(rows,budget):
    n=len(rows)
    dist=[[1 if loss(b,a)>budget else inf for b in rows] for a in rows]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                dist[i][j]=min(dist[i][j],dist[i][k]+dist[k][j])
    return min(dist[i][i] for i in range(n))
for d,m,n in [(2,4,4),(3,3,3),(3,3,4),(4,2,4)]:
    counts=Counter()
    for rows in combinations(product(range(m),repeat=d),n):
        p,e=direct(rows)
        counts[p,e]+=1
        if e>0:
            assert shortest(rows,e-1)<=d
            assert shortest(rows,e)==inf
    print('d,alphabet,n,total,pair gap,sharp factor 2:',d,m,n,sum(counts.values()),sum(v for (p,e),v in counts.items() if p<e),sum(v for (p,e),v in counts.items() if e==2*p and p>0))
for k in range(2,21):
    rows=[[(i-j)%k for j in range(k)] for i in range(k)]
    assert shortest(rows,k-2)==k
    assert shortest(rows,k-1)==inf
print('cyclic witnesses for sizes 2..20 checked')

"""Fixed-tournament optima for Gardenia. Standard Python >=3.10, no solver.
Integer polynomials in descending order in JSON and ascending internally.
Checks existence of a root by bracketing and uniqueness by monotonicity.
The intervals below are part of the mathematical statement, not estimates.
"""
import json
from fractions import Fraction
from math import lcm
from pathlib import Path
from functools import lru_cache

def check(ok):
    if not ok: raise ValueError('Certificate rejected')
def lohi(v,a,b,d):
    lo=hi=0
    for i,c in enumerate(v):
        y=c*a**i*d**(len(v)-1-i)
        z=c*b**i*d**(len(v)-1-i)
        lo+=min(y,z);hi+=max(y,z)
    return lo,hi
def run(m,base=None):
    if base is None:base=Path(__file__).parent
    data=json.loads((base/f'cert{m}.json').read_text())
    p=data['polynomial'][::-1]; r=len(p)-1
    n=m*2
    check(all(type(x)==int for x in p) and p[-1]>0)
    a=data['millionths']; b=a+1; d=10**6
    check(d<a<b<2*d)
    derivative=[(j+1)*v for j,v in enumerate(p[1:])]
    l,h=lohi(derivative,a,b,d)
    check(l>0 or h<0)
    sg=1 if l>0 else -1
    check(sg*lohi(p,a,a,d)[0]<0<sg*lohi(p,b,b,d)[0])
    for _ in range(120):
        a,b,d=2*a,2*b,2*d; mid=a+1
        val=sg*lohi(p,mid,mid,d)[0]
        if val<0:a=mid
        else:b=mid
    @lru_cache(None)
    def sign(v):
        if not any(v):return 0
        L,H=lohi(v,a,b,d)
        check(L>0 or H<0)
        return 1 if L>0 else -1
    def vectors(lst):
        rows=[[Fraction(x) for x in row[::-1]] for row in lst]
        den=lcm(*(x.denominator for row in rows for x in row))
        result=[]
        for row in rows:
            check(0<len(row)<=r)
            v=tuple(int(x*den) for x in row)+(0,)*(r-len(row))
            check(sign(v)==1)
            result.append(v)
        return result
    zero=(0,)*r
    def add(x,y):return tuple(i+j for i,j in zip(x,y,strict=True))
    def diff(x,y):return tuple(i-j for i,j in zip(x,y,strict=True))
    def mul(z,x):return tuple(z*i for i in x)
    def lead_x(x):
        # leading(p) times X times x reduced modulo p
        return diff(mul(p[-1],(0,)+x[:-1]),mul(x[-1],p[:-1]))
    u=vectors(data['weights'])
    check(len(u)==n)
    bits=data['bits']
    check(len(bits)==n-1)
    E=set()
    for i,row in enumerate(bits):
        check(len(row)==n-1-i and set(row)<=set('01'))
        for j,c in enumerate(row,i+1):E.add((i,j) if c=='1' else (j,i))
    hard={(j,j+1) for j in range(0,n,2)}
    check(all((i,(i+1)%n) in E for i in range(n)))
    # Primal lower certificate: independent all-pairs dynamic programming.
    tight=[]
    for tail in range(1,n,2):
        head=(tail+1)%n
        w=u[:]; w[head]=w[tail]=zero
        D=[[zero if i==j else None for j in range(n)] for i in range(n)]
        for i,j in E:D[i][j]=zero if (i,j) in hard else add(w[i],w[j])
        for k in range(n):
            for i in range(n):
                if D[i][k] is None:continue
                for j in range(n):
                    if D[k][j] is None:continue
                    y=add(D[i][k],D[k][j])
                    if D[i][j] is None or sign(diff(y,D[i][j]))<0:D[i][j]=y
        margin=diff(mul(p[-1],D[head][tail]),lead_x(add(u[head],u[tail])))
        check(sign(margin)>=0)
        if margin==zero:tight.append(tail)
    check(tight)
    # Upper certificate for THIS orientation, using a weighted sum of paths.
    lambdas=vectors(data['dual_weights'])
    check(lambdas)
    total=[zero]*n
    for lam,path in zip(lambdas,data['dual_paths'],strict=True):
        c,b=path[0],path[-1]
        check(b%2==1 and c==(b+1)%n and len(path)==len(set(path)))
        for i,j in zip(path,path[1:]):
            check((i,j) in E)
            if (i,j) in hard:continue
            for v in (i,j):
                if v not in (b,c):total[v]=add(total[v],mul(p[-1],lam))
        for v in (b,c):total[v]=diff(total[v],lead_x(lam))
    check(total==[zero]*n)
    print(f'm={m} fixed optimum ~{a/d:.15f}; degree of polynomial {r}; tight tails {tight}; dual paths {len(lambdas)}')
if __name__=='__main__':
    for m in range(4,12):run(m)


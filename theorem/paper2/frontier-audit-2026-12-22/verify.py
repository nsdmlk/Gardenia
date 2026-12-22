"""Proof checker. Only Python 3.10+ standard library. No solver or repository imports."""
import json, math
from itertools import combinations
from pathlib import Path
if not __debug__: raise RuntimeError("Run without -O")

# Integer ring Z[sqrt(2769)]. A pair (a,b) means a+b*sqrt(2769).
D=2769
def mul(x,y):
    a,b=x;c,d=y
    return (a*c+D*b*d,a*d+b*c)
def sub(x,y):return x[0]-y[0],x[1]-y[1]
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sign(x):
    a,b=x
    if a*b>=0:return (a+b>0)-(a+b<0)
    return (1 if a*a>D*b*b else -1)*(1 if a>0 else -1)
def scale(v,k):return (k*v[0],k*v[1])
Z=(0,0)
def positive_dependence(rows,quadratic):
    # Row reduction, retaining each row's coefficients in the initial list.
    size=len(rows)
    basis={}
    for i,r in enumerate(rows):
        row=r+[int(i==j) for j in range(size)]
        if quadratic:row=[(v,0) if isinstance(v,int) else v for v in row]
        for j in range(len(r)):
            a=row[j]
            if a==(Z if quadratic else 0):continue
            if j not in basis:
                basis[j]=row
                break
            b=basis[j]; p=b[j]
            if quadratic:
                row=[sub(mul(x,p),mul(y,a)) for x,y in zip(row,b)]
                g=math.gcd(*(v for x in row for v in x))
                if g:row=[(x//g,y//g) for x,y in row]
            else:
                row=[x*p-y*a for x,y in zip(row,b)]
                g=math.gcd(*row)
                if g:row=[v//g for v in row]
        else:
            co=row[-size:]
            if quadratic:
                # Direct check before accepting the elimination.
                for column in zip(*rows):
                    val=Z
                    for x,y in zip(co,column):val=add(val,mul(x,y))
                    assert val==Z
                co=list(map(sign,co))
            else:
                assert all(sum(x*y for x,y in zip(co,column))==0 for column in zip(*rows))
            if (max(co)>0 and min(co)>=0) or (min(co)<0 and max(co)<=0):return True
    return False

def setup(m):
    n=2*m
    fixed={(i,(i+1)%n) for i in range(n)}
    free=[(a,b) for a,b in combinations(range(n),2) if (a,b) not in fixed and (b,a) not in fixed]
    return fixed,free

def verify(m):
    fixed,free=setup(m); n=2*m
    tree=iter(json.loads(Path(__file__).with_name(f'tree{m}.json').read_text()))
    def row(d,known):
        c=[0]*n
        if isinstance(d,int):
            assert abs(d)<n
            c[abs(d)]=1
            if d<0:c[0]=-1
            return [(x,0) for x in c] if m==4 else c
        assert len(d) in (3,5) and all(0<=i<n for i in d)
        b,z,*mid,v=d
        a=(b+1)%n
        assert b%2 and z in (a,a+1) and v in (b-1,b)
        if mid:
            l,r=mid
            assert l==r or (l%2==0 and r==l+1)
            pays=[(z,l),(r,v)]
        else:pays=[(z,v)]
        for i,j in pays:
            assert (i,j) in known
            for w in (i,j):c[w]+=1 if w in (a,b) else 2
        if m==4:
            return [(28*x-37*int(i in (a,b)),-int(i in (a,b))) for i,x in enumerate(c)]
        return [10000*x-34179*int(i in (a,b)) for i,x in enumerate(c)]
    def visit(known):
        node=next(tree)
        if isinstance(node,int):
            assert 1<=node<=len(free)
            a,b=free[node-1]
            assert (a,b) not in known and (b,a) not in known
            x=visit(known|{(a,b)})
            y=visit(known|{(b,a)})
            return (x[0]+y[0],x[1]+y[1],1+max(x[2],y[2]))
        assert positive_dependence([row(d,known) for d in node],m==4),node
        return (1,2**(len(free)+n-len(known)),0)
    leaves,covered,depth=visit(fixed)
    assert next(tree,None) is None and covered==2**len(free)
    print(f'm={m}: OK. {leaves} leaves, depth {depth}, covers 2^{len(free)} orientations, exact arithmetic.')

def lower4():
    fixed,free=setup(4)
    tour=fixed|{(b,a) if i in (4,5,8,9,10,14,17) else (a,b)
                for i,(a,b) in enumerate(free,1)}
    # u=(1,1,1,1,4/3,(sqrt(2769)-23)/24,...), multiplied by 24
    u=[(24,0)]*4+[(32,0),(-23,1),(-23,1),(32,0)]
    assert all(sign(x)>0 for x in u)
    def ge(x,y):return sign(sub(x,y))>=0
    equal=[]
    for b in range(1,8,2):
        c=(b+1)%8
        w=[scale(v,1 if i in [b,c] else 2) for i,v in enumerate(u)]
        d=[[Z if i==j or (i%2==0 and j==i+1) else add(w[i],w[j])
            if (i,j) in tour else (10**6,0) for j in range(8)] for i in range(8)]
        for k in range(8):
            for i in range(8):
                for j in range(8):
                    via=add(d[i][k],d[k][j])
                    if ge(d[i][j],via):d[i][j]=via
        delta=sub(scale(d[c][b],28),mul((37,1),add(w[b],w[c])))
        print('tail',b,'distance',d[c][b],'slack x28',delta)
        assert sign(delta)>=0
        if delta==Z:equal.append(b)
    assert equal
    print('m=4: lower certificate OK, tight tails',equal)
if __name__=='__main__':
    lower4()
    for m in range(4,9):verify(m)


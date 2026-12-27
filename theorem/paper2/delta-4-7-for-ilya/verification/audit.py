"""Gardenia delta audit. CPython 3.12, Python standard library only."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from math import gcd
from collections import Counter
from pathlib import Path
import json
if not __debug__:raise RuntimeError("Do not use -O")
def read(f):return json.loads(Path(f).read_text(encoding="utf-8-sig"))
def lin(A,b):
    # Gauss-Jordan, free variables set to zero.
    T=[list(r)+[y] for r,y in zip(A,b,strict=True)]
    ans=[0]*len(A[0]);piv=[]
    for j in range(len(ans)):
        i=len(piv)
        h=next((h for h in range(i,len(T)) if T[h][j]),None)
        if h is None:continue
        T[i],T[h]=T[h],T[i]
        f=T[i][j]
        T[i]=[x/f if isinstance(f,K) else Q(x)/f for x in T[i]]
        for h in range(len(T)):
            if h!=i and T[h][j]:
                t=T[h][j]
                T[h]=[a-t*c for a,c in zip(T[h],T[i])]
        piv.append(j)
    for j,r in zip(piv,T):ans[j]=r[-1]
    assert all(dot(r,ans)==y for r,y in zip(A,b))
    return ans
def dot(a,b):return sum(i*j for i,j in zip(a,b,strict=True))
def ev(a,x):
    v=0
    for c in a:v=v*x+c
    return v
def interval(a,l,h):
    b=c=0
    for t in a:
        z=b*l,b*h,c*l,c*h
        b,c=min(z)+t,max(z)+t
    return b,c
def elt(x):return x if isinstance(x,K) else K([x])
class K:
    def __init__(self,a):
        a=list(a)
        while len(a)>d:
            t=Q(a.pop())/P[0]
            if t:
                for i,c in enumerate(P[1:]):a[-1-i]-=t*c
        self.v=tuple(a+[0]*(d-len(a)))
    def __add__(self,b):return K([x+y for x,y in zip(self.v,elt(b).v)])
    __radd__=__add__
    def __neg__(self):return K([-x for x in self.v])
    def __sub__(self,b):return self+-elt(b)
    def __rsub__(self,b):return -self+b
    def __bool__(self):return any(self.v)
    def __eq__(self,b):return self.v==elt(b).v
    def __mul__(self,b):
        a=[0]*(2*d-1)
        for i,x in enumerate(self.v):
            if x:
                for j,y in enumerate(elt(b).v):
                    if y:a[i+j]+=x*y
        return K(a)
    __rmul__=__mul__
    def __truediv__(self,b):return self*inv(elt(b).v)
    def __rtruediv__(self,b):return inv(self.v)*b
@lru_cache(None)
def inv(v):
    C=[(K(v)*K([0]*j+[1])).v for j in range(d)]
    return K(lin(list(zip(*C)),[1]+[0]*(d-1)))
@lru_cache(None)
def sign0(v):
    if not any(v):return 0
    a,b=interval(v[::-1],lo,hi)
    assert a*b>0
    return 1 if a>0 else -1
def sign(v):return sign0(elt(v).v)
def triples(q,E):
    a=[0]*n;b=a.copy();j=a.copy()
    if type(q)==int:
        assert abs(q)<n
        a[abs(q)]=1
        if q<0:a[0]=-1
    else:
        end,*path=q
        assert end%2==1 and 0<=end<n and path[-1]==end and path[0]==(end+1)%n
        assert len(set(path))==len(path)
        b[path[0]]=b[end]=1
        for l,r in zip(path,path[1:]):
            assert (l,r) in E
            if l%2==0 and r==l+1:continue
            for h in (l,r):
                if b[h]:j[h]+=1
                else:a[h]+=1
    return a,b,j
def excluded(q,E,extra=False):
    # Fraction-free forward elimination, tracking all combinations.
    A=[[10**6*x-D*y for x,y in zip(a,b)] for a,b,_ in (triples(u,E) for u in q)]
    if extra:A.append([1]*n)
    V={}
    for i,r in enumerate(A):
        z=r+[int(i==j) for j in range(len(A))]
        for j in range(n):
            if z[j]==0:continue
            if j not in V:V[j]=z;break
            t=V[j]
            z=[x*t[j]-y*z[j] for x,y in zip(z,t)]
            f=gcd(*z)
            if f>1:z=[x//f for x in z]
        else:
            v=z[n:]
            if min(v)>=0 or max(v)<=0:
                assert any(v) and not any(dot(v,c) for c in zip(*A))
                return True
    return False
def mat(q,E):
    a,b,j=triples(q,E)
    return [x-g*y for x,y in zip(a,b)],b,j
def upper(q,E,lim):
    M,B,J=zip(*(mat(u,E) for u in q))
    T=list(zip(*M))
    l=lin(T+[[1]*len(q)],[0]*n+[1])
    assert all(sign(x)>0 for x in l)
    b=[dot(l,r) for r in zip(*B)]
    j=[dot(l,r) for r in zip(*J)]
    I=[i for i in range(n) if any(T[i])]
    assert all(not b[i] and not j[i] for i in range(n) if i not in I)
    # Direct identity j = w M + t b and 1 = z M + c b.
    W=[list(T[i])+[b[i]] for i in I]
    t=lin(W,[j[i] for i in I])[-1]
    if not all(sign(b[i])>0 for i in I):
        assert sign(lin(W,[1]*len(I))[-1])>0
    assert sign(t)>=0 and sign(lim-t)>=0
    if t==target:
        assert sign(lim-Q(1,10**20)-t)<0
        stats['upper_minus_rejected']+=1
    stats['global_slope' if t==target else 'other_slope']+=1
def walk(E,left):
    q=next(tree)
    if type(q)==int:
        assert 0<q<=len(free)
        a,b=free[q-1]
        assert not E.intersection({(a,b),(b,a)})
        return walk(E|{(a,b)},left-1)+walk(E|{(b,a)},left-1)
    if excluded(q,E):stats['rational']+=1;return 2**left
    stats['critical']+=1
    rem=[(e,e[::-1]) for e in free if e not in E and e[::-1] not in E]
    assert len(rem)==left
    for arcs in (product(*rem) if m==4 else [()]):
        kind,z=next(hints);H=E|set(arcs)
        if kind=='drop':
            assert excluded(z,H,True)
            stats['drop']+=1
        else:
            assert kind=='keep'
            upper(z,H,target)
    return 2**left
def lower(E,u,eq,t):
    assert all(sign(x)>0 for x in u)
    rows=[];rhs=[]
    for q in eq:
        M,b,j=mat(q,E)
        if type(q)!=int:assert dot(M,u)==0
        rows.append(M);rhs.append(t*dot(b,u)-dot(j,u))
    v=lin(rows,rhs)
    stationary=[]
    high=[]
    for tail in range(1,n,2):
        head=(tail+1)%n
        den=u[tail]+u[head]
        bound=g*den
        slope=t*den+g*(v[tail]+v[head])
        adj=[[] for _ in range(n)]
        for i,k in E:
            c=h=0
            if i%2 or k!=i+1:
                for a in [i,k]:
                    if a in (tail,head):h+=u[a]
                    else:c+=u[a];h+=v[a]
            adj[i].append((k,c,h))
        def dfs(i,seen,gap,r,initial):
            if sign(gap)>0:
                stats['pruned']+=1;return
            if i==tail:
                assert not gap and sign(r)>=0
                stationary.append(elt(initial)/den)
                if sign(r-Q(1,10**20)*den)<0:high.append(1)
                stats['tight0']+=1
                if not r:stats['tight1']+=1
                return
            for k,c,h in adj[i]:
                if k not in seen:dfs(k,seen|{k},gap+c,r+h,initial+(u[i] if i==head and k!=i+1 else 0)+(u[k] if k==tail and i!=k-1 else 0))
        dfs(head,{head},-bound,-slope,0)
    assert high and stationary
    stats['lower_plus_rejected']+=1
    h=stationary[0]
    for a in stationary:
        if sign(a-h)<0:h=a
    assert sign(t-h)>=0
    print("fixed weights",m, float(ev(elt(h).v[::-1],lo)),"zero?",h==0,"strict loss?",sign(t-h)>0)
def irr(p):
    # Exclude monic factors of degree <= d/2 modulo p.
    if not P[0]%p:return False
    for k in range(1,d//2+1):
        for f in product(range(p),repeat=k):
            v=P.copy()
            for i in range(d+1-k):
                for j,h in enumerate(f,1):v[i+j]=(v[i+j]-v[i]*h)%p
            if not any(v[-k:]):return False
    return True
def run():
    global n,d,m,P,D,g,lo,hi,tree,hints,free,stats,target
    polys=[[3,-2,-2],[8,9,-1,-20,-16],[18,26,9,-45,-76,-32],[26,-53,47,100,-104,-128]]
    for m,P,D in zip(range(4,8),polys,[1215250,1311286,1410629,1432393]):
        stats=Counter();inv.cache_clear();sign0.cache_clear()
        n=2*m;d=len(P)-1;g=K([0,1])
        prime=next(p for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97) if irr(p))
        lo=Q(D,10**6);hi=lo+Q(1,10**6)
        der=[(d-j)*h for j,h in enumerate(P[:-1])]
        a,b=interval(der,lo,hi)
        assert a*b>0 and ev(P,lo)*ev(P,hi)<0
        for _ in range(175):
            t=(lo+hi)/2
            if ev(P,t)*ev(P,lo)<0:hi=t
            else:lo=t
        den=ev(der,g)
        target={4:lambda:(11*g+50)/84,5:lambda:ev([19,13,-2,-4],g)/den,
          6:lambda:ev([38,42,6,-14,-12],g)/den,
          7:lambda:ev([-7,118,-186,148,252,-176,-128],g)/(g*den)}[m]()
        assert target==ev([Q(a) for a in read('exact.json')[str(m)]],g)
        # Recover g from 1,t,...,t^(d-1), directly proving field equality.
        powers=[K([1])]
        for _ in range(d-1):powers.append(powers[-1]*target)
        rec=lin(list(zip(*(a.v for a in powers))),g.v)
        assert dot(rec,powers)==g
        print('m',m,'irreducible mod',prime,'g from delta (ascending)',list(map(str,rec)),flush=True)
        base={(i,(i+1)%n) for i in range(n)}
        free=[(i,j) for i in range(n) for j in range(i+2,n) if (i,j)!=(0,n-1)]
        cert=read(f'cert{m}.json');proof=read(f'delta{m}.json')
        E={(i,j) if b=='1' else (j,i) for i,s in enumerate(cert['bits']) for j,b in enumerate(s,i+1)}
        u=[ev([Q(t) for t in v],g) for v in cert['weights']]
        assert base<=E and len(E)==n*(n-1)//2
        if m==4:
            old=(g+16)/42
            lower(E,u,proof['old'],old)
            upper([[q[-1]]+q for q in cert['dual_paths']],E,old)
            E=base|{p if b=='1' else p[::-1] for p,b in zip(free,'11100110001100111111',strict=True)}
            u=[1,1,2,3*g-2,3*g-2,2,1,Q(6,5)]
        lower(E,u,proof['lower'],target)
        tree=iter(read(f'input/theorem/gamma_m_study/tree{m}.json'))
        hints=iter(proof['upper'])
        assert walk(base,len(free))==2**(m*(2*m-3))
        assert not list(tree) and not list(hints)
        print('PASS',m,stats,flush=True)
if __name__=='__main__':run()


"""Independent check of Gardenia 316f7e4. Python 3.12, SymPy 1.14.
Only data files and literal constants are read from the original distribution.
Call: python independent.py /path/to/Gardenia [lower|upper|all]"""
import ast,sys,json
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from collections import Counter
import sympy as sp
from sympy.polys.matrices import DomainMatrix as DM
if not __debug__: raise RuntimeError("Run without -O")
ROOT=Path(sys.argv[1])/'theorem'
S=ROOT/'gamma_m_study'
out=Path(__file__).resolve().parent
X=sp.Symbol("x")
P={4:3*X**2-2*X-2,5:8*X**4+9*X**3-X**2-20*X-16,
   6:18*X**5+26*X**4+9*X**3-45*X**2-76*X-32,
   7:26*X**5-53*X**4+47*X**3+100*X**2-104*X-128,
   8:10*X**5+133*X**4+30*X**3-204*X**2-172*X-48,
   9:X**5-90*X**4-16*X**3+124*X**2+96*X+32,
   10:2*X**4-37*X**3-8*X**2+60*X+32,11:18*X**8-225*X**7-198*X**6-95*X**5+458*X**4+539*X**3+184*X**2+456*X+288}
digits={4:1215250,5:1311286,6:1410629,7:1432393,8:1436176,9:1438279,10:1439583,11:1439602}
def data(path):return json.loads(path.read_text(encoding="utf-8-sig"))
def masks(m):
    n=2*m
    hard={(a,a+1) for a in range(0,n,2)}
    ring={(i,(i+1)%n) for i in range(n)}
    free=[ij for ij in combinations(range(n),2) if ij not in ring and ij[::-1] not in ring]
    return n,hard,ring,free
@lru_cache(None)
def field(m):
    p=sp.Poly(P[m],X)
    assert p.is_irreducible
    l=sp.Rational(digits[m],10**6); r=l+sp.Rational(1,10**6)
    assert p.count_roots(l,r)==1 and p.eval(l)*p.eval(r)<0
    a,b=p.refine_root(l,r,eps=sp.Rational(1,10**80))
    low=Q(a);width=Q(b)-low
    # Arithmetic is in Q[X]/p. Sign is evaluated at the isolated root above,
    # regardless of which embedding the symbolic package would select.
    F=sp.QQ.alg_field_from_poly(p)
    @lru_cache(None)
    def sign(z):
        if not z:return 0
        v=Q(0);bound=Q(0)
        for i,c in enumerate(reversed(z.to_list())):
            t=Q(int(c.numerator),int(c.denominator))
            v+=t*low**i
            if i:bound+=i*abs(t)*2**(i-1)
        assert abs(v)>width*bound
        return 1 if v>0 else -1
    return F,sign
def witness(m):
    if m==11:
        w=data(out/'witness11.json');return w['bits'],w['paths']
    if m not in (5,6):
        w=data(S/f'witness{m}.json')
        return w['bits'],w['paths']
    for node in ast.parse((ROOT/'gamma_exact.py').read_text(encoding='utf-8-sig')).body:
        if isinstance(node,ast.Assign) and getattr(node.targets[0],'id',None)=='WITNESSES':
            return ast.literal_eval(node.value)[m]
    raise ValueError(m)
def edges(bits,n,ring):
    assert len(bits)==n-1
    E=set()
    for i,row in enumerate(bits):
        assert len(row)==n-1-i and set(row)<=set('01')
        for j,h in enumerate(row,i+1):E.add((i,j) if h=='1' else (j,i))
    assert ring<=E and len(E)==n*(n-1)//2
    return E
def coeff(q,n,known,hard):
    # representation for paths [tail,head,...,tail] or weight constraints.
    v=[0]*n;b=[0]*n
    if isinstance(q,int):
        assert abs(q)<n
        v[abs(q)]=1
        if q<0:v[0]=-1
        return v,b
    i=q[0];j=(i+1)%n;path=q[1:]
    assert i in range(1,n,2) and (path[0],path[-1])==(j,i)
    assert len(set(path))==len(path)
    b[i]=b[j]=1
    for a,c in zip(path,path[1:]):
        assert (a,c) in known
        if (a,c) not in hard:v[a]+=1;v[c]+=1
    v[i]=v[j]=0
    return v,b
def algebra(raw,F):
    return [[F(x)-F.unit*y for x,y in zip(a,b)] for a,b in raw]
def kernel(rows,F):
    M=DM(rows,(len(rows),len(rows[0])),F)
    B=M.nullspace()
    assert (M*B.transpose()).is_zero_matrix
    return B.to_list()
def floyd(u,E,hard,m,t,sign,zero):
    n=2*m; tight=[];ratios=[]
    assert all(sign(h)>0 for h in u)
    for b in range(1,n,2):
        c=(b+1)%n;s=list(u);s[b]=s[c]=zero
        D=[[zero if i==j else None for j in range(n)] for i in range(n)]
        for i,j in E:D[i][j]=zero if (i,j) in hard else s[i]+s[j]
        for k in range(n):
            for i in range(n):
                if D[i][k] is None:continue
                for j in range(n):
                    if D[k][j] is None:continue
                    y=D[i][k]+D[k][j]
                    if D[i][j] is None or sign(y-D[i][j])<0:D[i][j]=y
        val=sign(D[c][b]-t*(u[b]+u[c]))
        assert val>=0,(m,b,'too short')
        if not val:tight.append(b)
        if isinstance(t,Q):ratios.append(Q(D[c][b],u[b]+u[c]))
    assert tight
    if ratios:assert min(ratios)==t
    return tight
def lower(m):
    n,hard,ring,_=masks(m)
    bits,paths=witness(m);E=edges(bits,n,ring)
    F,sign=field(m)
    rows=algebra([coeff([p[-1]]+p,n,E,hard) for p in paths],F)
    ker=kernel(rows,F)
    print("m",m,"nullity",len(ker),flush=True)
    assert len(ker)==1
    u=[z/ker[0][0] for z in ker[0]]
    hit=floyd(u,E,hard,m,F.unit,sign,F.zero)
    exact=[[str(z) for z in v.to_list()] for v in u]
    (out/f'weights{m}.json').write_text(json.dumps(dict(m=m,poly=str(P[m]),interval_start=digits[m],den=10**6,bits=bits,descending=exact),indent=1))
    print("LOWER",m,"OK; tight tails",hit,flush=True)
def rational(m):
    w=data((out if m==11 else S)/f'rational_m{m}.json')
    n,hard,ring,free=masks(m)
    E=edges(w['bits'],n,ring)
    best=data(S/f'best{m}.json')
    assert all((u if s==1 else u[::-1]) in E for u,s in zip(free,best['orient'],strict=True))
    t=Q(*w['bound'])
    hit=floyd(w["weights"],E,hard,m,t,lambda x:(x>0)-(x<0),0)
    print("RATIONAL",m,t,float(t),hit,flush=True)
def upper(m):
    n,hard,ring,free=masks(m)
    F,sign=field(m)
    it=iter(data(S/f'tree{m}.json'))
    stats=Counter()
    def visit(known):
        node=next(it)
        if isinstance(node,int):
            assert 0<node<=len(free)
            e=free[node-1]
            assert e not in known and e[::-1] not in known
            return visit(known|{e})+visit(known|{e[::-1]})
        raw=[coeff(p,n,known,hard) for p in node]
        q=[[1000000*x-digits[m]*y for x,y in zip(a,b)] for a,b in raw]
        mat=DM.from_list(q,sp.ZZ).transpose()
        ker=mat.nullspace()
        assert (mat*ker.transpose()).is_zero_matrix
        if any((min(v)>=0 and max(v)>0) or (max(v)<=0 and min(v)<0) for v in ker.to_list()):
            stats['rational']+=1
        else:
            exact=kernel([list(col) for col in zip(*algebra(raw,F))],F)
            assert any(len(set(sign(h) for h in u if h))==1 for u in exact),(m,node)
            stats['algebraic']+=1; print(m,len(known),len(node),node,flush=True)
        return 2**(len(free)+n-len(known))
    assert visit(ring)==2**len(free) and not list(it)
    print("UPPER",m,stats,"covers 2^",len(free),flush=True)
if __name__=='__main__':
    mode=sys.argv[2] if len(sys.argv)>2 else 'all'
    if mode in ('lower','all'):
        for m in range(4,12):lower(m)
        for m in (10,11):rational(m)
    if mode in ('upper','all'):
        for m in range(4,8):upper(m)



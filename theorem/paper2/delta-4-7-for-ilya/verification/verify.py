"""Exact checker. Run python verify.py input in this directory, without -O."""
from independent import *
from itertools import product
def triple(q):
    a,b=coeff(q,n,E,hard)
    j=[0]*n
    if isinstance(q,list):
        j[q[1]]=int(tuple(q[1:3]) not in hard)
        j[q[0]]=int(tuple(q[-2:]) not in hard)
    return ([F(x)-g*y for x,y in zip(a,b)],b,j)
def dot(x,y):return sum((a*b for a,b in zip(x,y,strict=True)),F.zero)
def outstr(x):return [str(a) for a in x.to_list()]
def show(x):return (outstr(x),sum(float(Q(str(c)))*gg**i for i,c in enumerate(reversed(x.to_list()))))
def read(z):
    a=F.zero
    for x in z:a=a*g+F(Q(x))
    return a
def lower(old=False):
    global E
    w=data(Path(f'cert{m}.json'))
    u=[read(z) for z in w['weights']]
    E=edges(w['bits'],n,ring)
    if m==4 and not old:
        E=ring|{e if t=='1' else e[::-1] for e,t in zip(free,'11100110001100111111',strict=True)}
        u=[F(1),F(1),F(2),3*g-F(2),3*g-F(2),F(2),F(1),F(6)/5]
    assert all(sign(x)>0 for x in u)
    rows=[]
    for q in d['old' if old else 'lower']:
        M,B,J=triple(q)
        if not isinstance(q,int):assert not dot(M,u)
        rows.append(M+[-dot(u,B),dot(u,J)])
    ker=kernel(rows,F)
    v=next(x for x in ker if x[-1])
    v=[x/v[-1] for x in v]
    delta=v[n];v=v[:n]
    print('lower',m,'old' if old else '',show(delta),flush=True)
    # Lexicographic Bellman inequalities for the full tournament.
    z=(F.zero,F.zero)
    def add(a,b):return (a[0]+b[0],a[1]+b[1])
    def lt(a,b):return (sign(a[0]-b[0]) or sign(a[1]-b[1]))<0
    for b in range(1,n,2):
        c=(b+1)%n
        wt=[(F.zero,u[i]) if i in (b,c) else (u[i],v[i]) for i in range(n)]
        costs=[(i,j,z if (i,j) in hard else add(wt[i],wt[j])) for i,j in sorted(E)]
        D=[None]*n;D[c]=z
        for _ in range(n-1):
            for i,j,k in costs:
                if D[i] is None:continue
                t=add(D[i],k)
                if D[j] is None or lt(t,D[j]):D[j]=t
        assert D[c]==z and all(not lt(add(D[i],k),D[j]) for i,j,k in costs)
        assert not lt(D[b],(g*(u[b]+u[c]),delta*(u[b]+u[c])+g*(v[b]+v[c])))
    return delta
def upper(rows):
    triples=[triple(q) for q in rows]
    M,B,J=zip(*triples)
    ker=kernel([list(t) for t in zip(*M)],F)
    assert len(ker)==1
    lam=[x/ker[0][0] for x in ker[0]]
    assert all(sign(x)>0 for x in lam)
    b=[dot(lam,t) for t in zip(*B)]
    j=[dot(lam,t) for t in zip(*J)]
    cols=[i for i in range(n) if any(r[i] for r in M)]
    assert all(not b[i] and not j[i] for i in range(n) if i not in cols)
    K=kernel([[r[i] for i in cols] for r in M],F)
    # Normalize only the participating coordinates. Either the right
    # kernel is one-dimensional or every coordinate is in the denominator.
    assert len(K)==1 or all(sign(b[i])>0 for i in cols)
    vals=[(dot(v,[j[i] for i in cols]),dot(v,[b[i] for i in cols])) for v in K]
    t=next(x/y for x,y in vals if y)
    assert all(x==y*t for x,y in vals)
    print('upper',m,len(rows),len(cols),show(t),flush=True)
    assert sign(t-delta)<=0
    return t
def rational_rows(q,partial,drop=False):
    raw=[coeff(p,n,partial,hard) for p in q]
    a=[[1000000*x-digits[m]*y for x,y in zip(v,b)] for v,b in raw]
    if drop:a.append([1]*n)
    mat=DM.from_list(a,sp.ZZ).transpose()
    K=mat.nullspace()
    assert (mat*K.transpose()).is_zero_matrix
    return any((min(v)>=0 and max(v)>0) or (max(v)<=0 and min(v)<0) for v in K.to_list())
def visit(partial):
    global E
    q=next(it)
    if type(q)==int:
        assert 1<=q<=len(free)
        i,j=free[q-1]
        assert (i,j) not in partial and (j,i) not in partial
        visit(partial|{(i,j)});visit(partial|{(j,i)});return
    if rational_rows(q,partial):stats['early']+=1;return
    stats['critical']+=1
    variants=product(*[(e,e[::-1]) for e in free if e not in partial and e[::-1] not in partial]) if m==4 else [()]
    for v in variants:
        E=partial|set(v)
        kind,rows=next(certs);stats[kind]+=1
        if kind=='drop':assert rational_rows(rows,E,True)
        else:
            assert kind=='keep'
            upper(rows)
results={}
for m in range(4,8):
    F,sign=field(m);g=F.unit
    gg=next(float(x) for x in sp.nroots(P[m],n=20) if x.is_real and digits[m]/1e6<float(x)<(digits[m]+1)/1e6)
    n,hard,ring,free=masks(m)
    d=data(Path(f'delta{m}.json'))
    if m==4:
        delta=lower(True)
        assert upper([[p[-1]]+p for p in data(Path('cert4.json'))['dual_paths']])==delta
    delta=lower()
    results[m]=outstr(delta)
    it=iter(data(S/f'tree{m}.json'));certs=iter(d['upper']);stats=Counter()
    visit(ring)
    assert not list(it) and not list(certs)
    print('OK',m,stats,flush=True)
Path('exact.json').write_text(json.dumps(results,indent=2))

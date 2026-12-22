"""Re-derive the constraints in gaps.py with rational vectors and explicit formulas."""
from fractions import Fraction as Q
from itertools import combinations
from gaps import instance
def audit(code):
    n,pairs,source=instance(code)
    chains=[(0,1),(2,2),(3,4)]+([(5,5)] if code=='11' else [])
    comp={(0,1),(3,4)}
    assert pairs==[e for e in combinations(range(n),2) if e not in comp]
    def ray(a):
        a=tuple(a)
        scale=next((abs(x) for x in a if x),1)
        return tuple(Q(x,scale) for x in a)
    def key(ls,opts):return (tuple(sorted(ls)),tuple(sorted(map(ray,opts))))
    expected=set()
    h=Q(24179,20000);k=h+Q(1,2)
    def form(func):
        return tuple(func([int(i==j) for j in range(n)]) for i in range(n))
    anchors=[(i,i) for i in range(n)]+sorted(comp)
    for (a,b),(c,d) in zip(chains,chains[1:]+chains[:1]):
        for v in {a,b}:
            for w in {c,d}:
                def room(u):
                    f=h*u[b] if b==v else k*u[b]-u[a]
                    g=h*u[c] if c==w else k*u[c]-u[d]
                    return f+g
                for t,s in anchors+([(-1,-1)] if a!=b and c!=d else []):
                    if t<0:
                        arcs=[(w,v)]
                        alts=[form(lambda u:-room(u))]
                    else:
                        arcs=[(w,t),(s,v)]
                        alts=[form(lambda u:u[t]+u[s]-room(u))]
                        if b==a and b!=s:alts.append(form(lambda u:u[s]-h*u[b]))
                        if c==d and c!=t:alts.append(form(lambda u:u[t]-h*u[c]))
                    literals=set()
                    for i,j in arcs:
                        if (j,i) in comp:break
                        if i==j or (i,j) in comp:continue
                        number=1+pairs.index((min(i,j),max(i,j)))
                        literals.add(-number if i<j else number)
                    else:
                        if not any(-p in literals for p in literals):expected.add(key(literals,alts))
    if code=='10':
        for direction in (1,-1):
            def by_index(u,i):
                A,B,p,C,D=u[::direction]
                L=k*D-C+h*A
                limits=[h*p,L/2,h*(p+C)/2]
                return ([A-h*(B+p),2*p-L,2*p-h*(p+C)]+[2*A-h*(p+q) for q in limits])[i]
            expected.add(key([], [form(lambda u:by_index(u,i)) for i in range(6)]))
    assert expected=={key(*c) for c in source}
    print(code,len(expected),'distinct clauses agree')
if __name__=='__main__':
    audit('10');audit('11')

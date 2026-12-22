"""Compression of free stretches. Generate exact certificates using a floating search."""
from itertools import combinations,product
from functools import lru_cache
import sys,json
def instance(pattern,num=34179,den=10000):
    n=2*len(pattern)+pattern.count("1")
    blocks=[];cursor=0
    for bit in pattern:
        blocks.append((cursor,cursor+1));cursor+=2
        if bit=="1":blocks.append((cursor,cursor));cursor+=1
    hard=[(i,j) for i,j in blocks if i!=j]
    free=[ij for ij in combinations(range(n),2) if ij not in hard]
    orient={e:z*q for q,(i,j) in enumerate(free,1) for e,z in [((i,j),1),((j,i),-1)]}
    h=num-den;k=num;r=2*den
    # clauses are lists of signed orientation literals followed by strict linear alternatives.
    clauses=[]
    for index,(a,b) in enumerate(blocks):
        c,d=blocks[(index+1)%len(blocks)]
        for v,w in product(sorted({a,b}),sorted({c,d})):
            for t,s in [(i,i) for i in range(n)]+hard+[(-1,-1)]:
                direct=t==-1
                if direct and (a==b or c==d):continue
                edges=[(w,v)] if direct else [(w,t),(s,v)]
                if any((j,i) in hard for i,j in edges):continue
                lits=sorted(set(-orient[e] for e in edges if e in orient))
                if any(-j in lits for j in lits):continue
                vec=[0]*n
                vec[b]-=h if v==b else k
                vec[c]-=h if w==c else k
                if v!=b:vec[v]+=r
                if w!=c:vec[w]+=r
                if not direct:vec[t]+=r;vec[s]+=r
                choices=[tuple(vec)]
                if a==b or c==d:
                    e=[0]*n;e[s if a==b else t]+=r;e[a if a==b else c]-=h
                    if max(e)>0:choices.append(tuple(e))
                clauses.append((tuple(lits),tuple(choices)))
    if pattern=='10':
        def obstruction(A,B,p,C,D):
            def vec(*terms):
                row=[0]*n
                for a,v in terms:row[a]+=v
                return tuple(row)
            return (vec((A,r),(B,-h),(p,-h)),
                    vec((p,2*r),(D,-k),(C,r),(A,-h)),
                    vec((p,2*r),(C,-h),(p,-h)),
                    vec((A,2*r*r),(p,-h*(r+h))),
                    vec((A,4*r*r),(p,-2*h*r),(D,-h*k),(C,h*r),(A,-h*h)),
                    vec((A,4*r*r),(p,-2*h*r),(p,-h*h),(C,-h*h)))
        for seq in [list(range(n)),list(reversed(range(n)))]:
            clauses.append(((),obstruction(*seq)))
    return n,free,clauses
def search(pattern):
    import numpy as np
    from scipy.optimize import linprog
    n,free,clauses=instance(pattern)
    eye=np.eye(n,dtype=int)
    rows=[tuple(map(int,row)) for row in eye]+list(dict.fromkeys(v for _,vs in clauses for v in vs))
    ix={v:i for i,v in enumerate(rows)}
    A=np.array(rows,dtype=float)
    A/=np.maximum(1,abs(A).max(axis=1))[:,None]
    tree=[]
    keys=[(l,tuple(ix[v] for v in vs)) for l,vs in clauses]
    def dfs(g,extra):
        left=[];active=set(range(n))|extra
        for ls,opts in keys:
            if any(i in g for i in ls):continue
            todo=tuple(i for i in ls if -i not in g)
            if not todo and len(opts)==1:active.add(opts[0])
            else:left.append((todo,opts))
        ids=sorted(active)
        B=A[ids]
        sol=linprog(np.ones(n),-B,-np.ones(len(B)),method='highs')
        if not sol.success:
            dual=linprog(np.ones(len(B)),A_eq=np.vstack([B.T,np.ones(len(B))]),b_eq=[0]*n+[1],method='highs-ds')
            assert dual.success
            tree.append([ids[i] for i in np.where(dual.x>1e-10)[0]])
            return
        scores={}
        slack=A@sol.x
        for todo,opts in left:
            if any(a in active for a in opts):continue
            bad=max(slack[a] for a in opts)<1e-7
            if not todo:
                if bad:
                    tree.append(-1-keys.index((next(ls for ls,a in keys if a==opts and not any(i in g for i in ls) and all(-i in g for i in ls)),opts)))
                    for o in opts:dfs(g,extra|{o})
                    return
            else:
                for i in todo:scores[abs(i)]=scores.get(abs(i),0)+(10 if len(todo)==1 else 1)*(6 if bad else 1)
        if not scores:raise ValueError(('open',g,sol.x/sol.x.min()))
        z=max(scores,key=scores.get)
        tree.append(z);dfs(g|{z},extra);dfs(g|{-z},extra)
    dfs(set(),set())
    print(pattern,len(tree),flush=True)
    with open(f'gap{pattern}.json','w') as f:json.dump(tree,f,separators=(',',':'))
if __name__=='__main__':
    for pattern in sys.argv[1:]:search(pattern)

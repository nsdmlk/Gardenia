"""Optional discovery only. Verification is a separate Python program."""
import numpy as np
from itertools import combinations,product
from scipy.optimize import linprog
import sys,json,math
m=int(sys.argv[1]); n=2*m
T=(37+math.sqrt(2769))/28 if m==4 else 3.4179
arcs=[(i,(i+1)%n) for i in range(n)]
free=[(i,j) for i,j in combinations(range(n),2) if (i,j) not in arcs and (j,i) not in arcs]
idx={e:s*(i+1) for i,(a,b) in enumerate(free) for e,s in [((a,b),1),((b,a),-1)]}
data=[]
def add(edges,cost,need,desc):
    if any((j,i) in arcs or i==j for i,j in edges):return
    key=frozenset(idx[e] for e in edges if e in idx)
    if any(-a in key for a in key):return
    data.append((sorted(key),cost-T*need,desc))
eye=np.eye(n,dtype=int)
for i in range(0,n,2):
    b=i+1;c=(i+2)%n
    need=eye[b]+eye[c];w=2*eye;w[[b,c]]=eye[[b,c]]
    for v,z in product([i,b],[c,c+1]):
        add([(z,v)],w[z]+w[v],need,[b,z,v])
        for a,d in [(i,i) for i in range(n)]+arcs[::2]:
            add([(z,a),(d,v)],w[z]+w[v]+w[a]+w[d],need,[b,z,a,d,v])
for i in range(n):add([],eye[i],0,i)
for i in range(1,n):add([],eye[i]-eye[0],0,-i)
keys,M,desc=zip(*data)
M=np.array(M)
K=np.array([k+[0]*(2-len(k)) for k in keys])
group={}
for j,k in enumerate(keys):group.setdefault(tuple(k),[]).append(j)
first=np.array([v[0] for v in group.values()])
order=np.array([j for v in group.values() for j in v])
starts=np.cumsum([0]+[len(v) for v in group.values()])[:-1]
proof=[]
def dfs(state):
    s=state[K]
    active=np.where((s==1).all(axis=1))[0]
    A=M[active]
    lp=linprog(np.ones(n),-A,-np.ones(len(A)),method='highs')
    if not lp.success:
        dual=linprog(np.ones(len(A)),A_eq=np.vstack([A.T,np.ones(len(A))]),b_eq=[0]*n+[1],method='highs-ds')
        if not dual.success:raise ValueError(str(lp.message))
        proof.append([desc[active[i]] for i in np.where(dual.x>1e-11)[0]])
        return
    wt=np.zeros(len(M))
    t=s[first]
    cost=np.minimum.reduceat((M@lp.x)[order],starts)
    wt[first]=np.where((t<0).any(axis=1),0,(1+np.clip(1-cost,0,5))*np.where(t.sum(axis=1)==1,10,1))
    scores=np.bincount(abs(K).ravel(),(wt[:,None]*(s==0)).ravel())
    z=int(np.argmax(scores))
    if z==0:raise ValueError(('open',lp.x/lp.x.min()))
    proof.append(z)
    for a in [z,-z]:
        state[a],state[-a]=1,-1
        dfs(state)
    state[z]=state[-z]=0
state=np.zeros(2*len(free)+1,dtype=int)
state[0]=1
dfs(state)
with open(f'compact{m}.json','w') as f:json.dump(proof,f,separators=(',',':'))
print(m,T,len(proof),flush=True)


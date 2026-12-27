from independent import *
import numpy as np
from scipy.optimize import linprog
def paths(E,limit=3):
 for i in range(1,n,2):
  def walk(q,k):
   if q[-1]==i:
    yield [i]+q;return
   for v in adj[q[-1]]:
    z=k-((q[-1],v) not in hard)
    if z>=0 and v not in q:yield from walk(q+[v],z)
  adj=[[j for j in range(n) if (v,j) in E] for v in range(n)]
  yield from walk([(i+1)%n],limit)
def mat(Qs,E):
 M=[];B=[];J=[]
 for q in Qs:
  a,b=coeff(q,n,E,hard);j=[0]*n
  if type(q)==list:
   j[q[1]]=int(tuple(q[1:3]) not in hard);j[q[0]]=int(tuple(q[-2:]) not in hard)
  M.append(np.array(a)-g*np.array(b));B.append(b);J.append(j)
 return map(np.array,(M,B,J))
log=open('scan.log').read()
for m in range(4,8):
 n,hard,ring,free=masks(m)
 w=data(Path(f'cert{m}.json'));E=edges(w['bits'],n,ring)
 g=sorted(t.real for t in np.roots(w['polynomial']) if abs(t.imag)<1e-7 and 1.2<t.real<1.5)[0]
 u=np.array([np.polyval([float(Q(t)) for t in a],g) for a in w['weights']])
 L=list(paths(E,5));M,B,J=mat(L,E)
 active=M@u<1e-7
 r=linprog([0]*n+[-1],-np.c_[M,-B@u][active],(J@u)[active],bounds=(None,None))
 print('LOWER',m,-r.fun,'active',sum(active),np.linalg.matrix_rank(M[active],tol=1e-8))
 it=iter(data(S/f'tree{m}.json'))
 def visit(E):
  q=next(it)
  if type(q)==int:
   i,j=free[q-1];visit(E|{(i,j)});visit(E|{(j,i)});return
  if str(q) not in log:return

  if m>4:check(E);return
  import itertools
  for v in itertools.product(*[(e,e[::-1]) for e in free if e not in E and e[::-1] not in E]):check(E|set(v))
 results=[]
 def check(E):
  P=list(paths(E,3))+[-i for i in range(1,n)]+list(range(n))
  A,B,J=mat(P,E)
  r=linprog([0]*n,-A,np.zeros(len(A)),[np.ones(n)],[1])
  if not r.success:
   M=A+(g-digits[m]*1e-6)*B
   sol=linprog(np.ones(len(P)),A_eq=M.T,b_eq=-np.ones(n))
   assert sol.success
   results.append(['drop',[P[i] for i in np.flatnonzero(sol.x>1e-9)]])
   return
  u=r.x
  act=A@u<1e-6
  r=linprog([0]*n+[-1],-np.c_[A,-B@u][act],(J@u)[act],bounds=(None,None))
  ids=np.flatnonzero(act)[-r.ineqlin.marginals>1e-8]
  results.append(['keep',[P[i] for i in ids]])
 visit(ring)
 def lowerdata(E,u):
  L=list(paths(E,5));M,B,J=mat(L,E)
  active=M@u<1e-7
  assert min(M@u)>-1e-7
  r=linprog([0]*n+[-1],-np.c_[M,-B@u][active],(J@u)[active],bounds=(None,None))
  print('lower',m,-r.fun)
  print('zeros',np.flatnonzero(abs(r.x[:-1])<1e-8))
  return [L[i] for i in np.flatnonzero(active)[r.ineqlin.residual<1e-7]]+[int(i) for i in np.flatnonzero(abs(r.x[:-1])<1e-8)]
 old=lowerdata(E,u)
 if m==4:
  E=ring|{e if t=='1' else e[::-1] for e,t in zip(free,'11100110001100111111')}
  u=np.array([1,1,2,3*g-2,3*g-2,2,1,1.2])
 json.dump(dict(upper=results,lower=lowerdata(E,u),old=old),open(f'delta{m}.json','w'))

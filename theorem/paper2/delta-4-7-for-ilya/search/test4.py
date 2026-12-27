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
for m in range(4,5):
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

  import itertools
  for v in itertools.product(*[(e,e[::-1]) for e in free if e not in E and e[::-1] not in E]):check(E|set(v))
 def check(E):
  P=list(paths(E,6))+[-i for i in range(1,n)]
  A,B,J=mat(P,E)
  h=1e-4
  r=linprog([0]*n,-A,np.zeros(len(A)),[np.ones(n)],[1])
  if not r.success:return
  u=r.x
  unique=True
  for j in range(n):
   t=linprog(-np.eye(n)[j],-A,np.zeros(len(A)),[np.ones(n)],[1])
   if -t.fun>u[j]+1e-6:unique=False;break
  act=A@u<1e-6
  r=linprog([0]*n+[-1],-np.c_[A,-B@u][act],(J@u)[act],bounds=(None,None))
  print('bound',round(-r.fun,10),unique,u.round(4),''.join(str(int(e in E)) for e in free))
 visit(ring)

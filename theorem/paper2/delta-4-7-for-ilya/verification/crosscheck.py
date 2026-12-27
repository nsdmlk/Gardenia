"""Independent slope extraction by determinant interpolation over Z."""
from pathlib import Path
import json,sympy as sp
x,y=sp.symbols('x y')
def load(f):return json.loads(Path(f).read_text())
for m in range(4,8):
 w=load(f'cert{m}.json')
 p=sp.Poly.from_list(w['polynomial'],x,domain=sp.QQ)
 assert p.is_irreducible
 vals=[]
 for kind,rows in load(f'delta{m}.json')['upper']:
  if kind!='keep':continue
  N=2*m
  A=sp.zeros(len(rows),N); B=A.copy(); J=A.copy()
  for r,q in enumerate(rows):
   if isinstance(q,int):
    A[r,abs(q)]=1
    if q<0:A[r,0]=-1
    continue
   ends=(q[1],q[-1])
   for v in ends:B[r,v]=1
   for i,j in zip(q[1:],q[2:]):
    if i%2==0 and i+1==j:continue
    for v in [i,j]:
     if v in ends:J[r,v]+=1
     else:A[r,v]+=1
  cols=[i for i in range(N) if any(A[:,i]) or any(B[:,i])]
  if len(cols)!=len(rows):
   assert m==4 and len(rows)==5
   continue
  A,B,J=[M[:,cols] for M in [A,B,J]]
  D=[];T=[]
  for i in range(m+1):
   H=A-i*B
   D.append((i,H.det(method='domain-ge')))
   der=0
   for r in range(len(rows)):
    L=H.copy();L[r,:]=J[r,:];der+=L.det(method='domain-ge')
   T.append((i,der))
  d=sp.Poly(sp.interpolate(D,x),x,domain=sp.QQ)
  t=sp.Poly(sp.interpolate(T,x),x,domain=sp.QQ)
  assert d.rem(p).is_zero
  slope=(-t*d.diff().invert(p)).rem(p)
  vals.append(slope)
  print(m,sp.factor(d.as_expr()),sp.factor(t.as_expr()),flush=True)
 assert len(vals)==2 and vals[0]==vals[1]
 v=vals[0].as_expr()
 assert [str(t) for t in vals[0].all_coeffs()]==load('exact.json')[str(m)]
 h=sp.Poly(sp.resultant(p.as_expr(),y-v,x),y).clear_denoms(convert=True)[1].primitive()[1]
 assert h.is_irreducible and h.degree()==p.degree()
 print('slope',m,sp.factor(v),'minimal',h.as_expr(),flush=True)

"""Counterfactual checks, read-only, on in-memory copies of the inputs."""
from copy import deepcopy
from contextlib import redirect_stdout
from io import StringIO
import audit as a
from fractions import Fraction as Q
lower,upper,walk,read=a.lower,a.upper,a.walk,a.read
counts={}
def reject(name,f,*args):
    try:f(*args)
    except AssertionError:counts[name]=counts.get(name,0)+1
    else:raise AssertionError(("false acceptance",a.m,name))
def anti_lower(E,u,eq,t):
    lower(E,u,eq,t)
    h=Q(1,10**25)
    # Changing t alone while retaining the same binding equalities must fail.
    reject("inflated lower",lower,E,u,eq,t+h)
    w=list(u);w[1]+=h
    reject("perturbed weight",lower,E,w,eq,t)
    # Reflection with reversal of all directions.
    r=lambda i:(1-i)%a.n
    H={(r(j),r(i)) for i,j in E}
    def reflect(q):
        if type(q)==int:return r(q)
        return [r(q[1])]+list(map(r,q[:0:-1]))
    lower(H,[u[r(i)] for i in range(a.n)],list(map(reflect,eq)),t)
    counts["reflected"]=counts.get("reflected",0)+1
def anti_upper(q,E,lim):
    prior=a.stats['global_slope']
    upper(q,E,lim)
    if a.stats['global_slope']>prior:
        reject("deflated upper",upper,q,E,lim-Q(1,10**25))
    path=next(p for p in q if type(p)==list)
    reject("missing used arc",upper,q,E-{tuple(path[1:3])},lim)
def anti_walk(E,left):
    if len(E)==a.n:
        real=a.tree
        first=read(f'input/theorem/gamma_m_study/tree{a.m}.json')[0]
        a.tree=iter([first,first])
        reject("duplicate split",walk,E,left)
        a.tree=real
    return walk(E,left)
a.lower=anti_lower;a.upper=anti_upper;a.walk=anti_walk
with redirect_stdout(StringIO()):a.run()
print(counts)

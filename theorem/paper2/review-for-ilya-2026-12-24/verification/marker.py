"""Generate the transfer conditions without importing project code. cvc5 1.5.0."""
from fractions import Fraction as Q
import cvc5 as cv
from itertools import combinations
from pathlib import Path
import sys
from math import lcm,gcd
from functools import reduce
from operator import add
h=Q(24179,20000)
k=h+Q(1,2)
def run(code):
    endpoints=[]; gaps=[];n=0
    for bit in code:
        endpoints.append((n,n+1));n+=2
        gaps.append(n if bit=='1' else None);n+=int(bit)
    markers={}
    if '0' in code:
        for i,p in enumerate(gaps):
            if p is not None: markers[i]=(n,n+1);n+=2
    # Vector of rational coefficients of a form in the weights.
    class V(tuple):
        def __add__(a,b):return V(x+y for x,y in zip(a,b))
        def __sub__(a,b):return V(x-y for x,y in zip(a,b))
        def __rmul__(a,c):return V(c*x for x in a)
    u=[V(Q(int(i==j)) for j in range(n)) for i in range(n)]
    def linear(v,weak=False):
        den=lcm(*(q.denominator for q in v));z=[int(den*q) for q in v]
        g=gcd(*z) or 1
        def sumside(d):
            a=[f'(* {d*c//g} u{i})' for i,c in enumerate(z) if c*d>0]
            return '0' if not a else a[0] if len(a)==1 else '(+ '+' '.join(a)+')'
        return '('+('>=' if weak else '>')+' '+sumside(1)+' '+sumside(-1)+')'
    formula=['(set-logic QF_LRA)']
    for i in range(n):
        formula.extend([f'(declare-const u{i} Real)',f'(assert (>= u{i} 1))'])
    free=[ij for ij in combinations(range(n),2) if ij not in endpoints]
    for j in range(len(free)):formula.append(f'(declare-const b{j+1} Bool)')
    for i,(l,r) in markers.items():
        p=u[gaps[i]]
        for x in (l,r):
            for form in (u[x]-p,h*p-u[x]):formula.append('(assert '+linear(form,True)+')')
    base=len(formula)
    def forbid(seq,forms):
        parts=set()
        for i,j in seq:
            if i==j or (i,j) in endpoints: continue
            if (j,i) in endpoints: return
            a,b=sorted((i,j))
            q=free.index((a,b))+1
            lit=q if i>j else -q
            if -lit in parts:return
            parts.add(lit)
        terms=[f'b{p}' if p>0 else f'(not b{-p})' for p in sorted(parts)]
        terms.extend(linear(v) for v in forms)
        clause=terms[0] if len(terms)==1 else '(or '+' '.join(terms)+')'
        formula.append('(assert '+clause+')')
    anchors=[(j,j) for j in range(n)]+endpoints
    def step(v,w,score,J=None,back=False,direct=False):
        def emit(edge,forms):forbid([e[::-1] if back else e for e in edge],forms)
        if direct:
            emit([(w,v)],[(-1)*score]+([2*u[v]-J] if J is not None else []))
        for t,s in anchors:
            if back:t,s=s,t
            opt=[u[s]+u[t]-score]
            if J is not None and max(2*u[t]-J)>0:opt.append(2*u[t]-J)
            emit([(s,v),(w,t)],opt)
    for i,(A,B) in enumerate(endpoints):
        C,D=endpoints[(i+1)%len(code)]
        left=[(A,k*u[B]-u[A]),(B,h*u[B])]
        right=[(C,h*u[C]),(D,k*u[C]-u[D])]
        if gaps[i] is None:
            for v,F in left:
                for w,G in right:step(v,w,F+G,direct=True)
            continue
        p=gaps[i];marks=markers.get(i,())
        for back,side in enumerate([left,right]):
            for z in (p,)+marks:
                close=bool(marks) and z==marks[back]
                a=u[z] if close else u[p]
                J=h*(h*u[p]+a) if close else (2*h)*u[p]
                for v,F in side:step(v,z,F+h*a,J,back,close)
    text='\n'.join(formula)+'\n'
    tm=cv.TermManager();solver=cv.Solver(tm)
    solver.setOption("produce-proofs","true");solver.setOption("check-proofs","true")
    parser=cv.InputParser(solver);parser.setStringInput(cv.InputLanguage.SMT_LIB_2_6,text,code)
    while True:
        cmd=parser.nextCommand()
        if cmd.isNull():break
        assert not cmd.invoke(solver,parser.getSymbolManager()).strip()
    result=solver.checkSat()
    print(code,n,len(formula)-base,result,flush=True)
    assert result.isUnsat() and solver.getProof()
if __name__=="__main__":
    if not __debug__:raise ValueError("Do not disable assertions")
    for code in sys.argv[1:] or ['10','11','100','111','110']:run(code)


"""Reproduce the sign problem and apply a process-only fix. No files modified."""
from pathlib import Path
import sys, json
from fractions import Fraction as Q
root=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(root))
import theorem.gamma_exact as G
here=Path(__file__).parent
before=G.Root.__init__
def init(self,m):
    before(self,m)
    for _ in range(1500):
        mid=(self.lo+self.hi)/2
        if G.evaluate(self.p,mid)<0:self.lo=mid
        else:self.hi=mid
G.Root.__init__=init
product=G.Root.product
def fixed(self,a,b):
    v=product(self,a,b)
    return tuple(-x for x in v) if self.p[-1] < 0 and self.degree%2==0 else v
for m in (10,11):
    c=json.loads((here/f'cert{m}.json').read_text())
    w=json.loads(((here/'witness11.json') if m==11 else (root/'theorem/gamma_m_study/witness10.json')).read_text())
    G.ROOTS[m]=(tuple(-x for x in reversed(c['polynomial'])),Q(c['millionths'],10**6))
    G.WITNESSES[m]=(w['bits'],w['paths'])
    if m==10:
        try:G.lower(m)
        except ValueError as ex:
            if str(ex)!='short return path':raise
            print('Observed without sign correction:',ex)
        else:print('The original verifier no longer fails')
    G.Root.product=fixed
    print(m,len(G.lower(m)),'weights accepted with positive multiplier')


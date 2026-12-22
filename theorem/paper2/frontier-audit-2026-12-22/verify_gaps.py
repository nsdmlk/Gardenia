"""Check the gap proofs with integer arithmetic. No external packages."""
from pathlib import Path
import json
from gaps import instance
from verify import positive_dependence

def check(pattern):
    assert pattern in ('10','11')
    n,pairs,clauses=instance(pattern)
    # Each entry stands for a strict inequality row dot u > 0.
    rows=[tuple(int(i==j) for i in range(n)) for j in range(n)]
    rows.extend(dict.fromkeys(v for _,vs in clauses for v in vs))
    lookup={v:i for i,v in enumerate(rows)}
    guards=[(set(lits),[lookup[v] for v in vs]) for lits,vs in clauses]
    tree=iter(json.loads(Path(__file__).with_name('gap'+pattern+'.json').read_text()))
    def visit(true,extra):
        label=next(tree)
        false={-i for i in true}
        if isinstance(label,list):
            active=set(range(n))|extra
            for ls,ids in guards:
                if len(ids)==1 and ls<=false:active.add(ids[0])
            assert set(label)<=active
            assert positive_dependence([list(rows[i]) for i in label],False)
            return 1
        if label>0:
            assert label<=len(pairs) and label not in true|false
            return visit(true|{label},extra)+visit(true|{-label},extra)
        assert 1<=-label<=len(guards)
        lits,opts=guards[-label-1]
        assert lits<=false
        return sum(visit(true,extra|{i}) for i in opts)
    leaves=visit(set(),set())
    assert next(tree,None) is None
    print('gap',pattern,leaves,'leaves OK')
if __name__=='__main__':
    check('10');check('11')

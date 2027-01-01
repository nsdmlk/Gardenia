"""Verify the published tables, DOI links and the elementary timing comparison offline."""
import csv, pathlib, sys, tempfile, subprocess, collections
p = pathlib.Path(__file__).resolve().parent
with open(p/'matrix.tsv',encoding='utf8') as f:
    rows = list(csv.DictReader(f,delimiter='|'))
with open(p/'sources.csv',encoding='utf8') as f:
    sources = list(csv.DictReader(f))
assert len(rows)==len(sources)==len(set(x['doi'] for x in rows))==22
assert collections.Counter(x['level'] for x in rows)=={'T':15,'A':6,'B':1}
for x,y in zip(rows,sources):
    assert y['key']==x['id'] and y['verification']==x['level'] and y['source']==x['source']
    assert y['doi']=='https://doi.org/'+x['doi'] and y['locator']==x['locator']
    assert y['preprint']==('https://arxiv.org/abs/'+x['version'] if x['version'] else '')
with tempfile.TemporaryDirectory() as t:
    d=pathlib.Path(t)
    (d/'matrix.tsv').write_bytes((p/'matrix.tsv').read_bytes())
    subprocess.run([sys.executable,str(p/'tables.py')],cwd=t,check=True)
    for i in range(1,6):
        k='table%d.tex'%i
        assert (p/k).read_bytes()==(d/k).read_bytes()
from fractions import Fraction
assert 114*(Fraction(1000,75)-13)==38
assert not sys.flags.optimize
print('22 records, 5 tables, 38 ms arithmetic PASS. No online search or validation of scientific priority.')

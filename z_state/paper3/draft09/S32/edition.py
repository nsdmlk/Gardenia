"""Build editorial revision with only S31 changes, using DRAFT08 Overleaf."""
import pathlib,sys,zipfile,hashlib,difflib
source=pathlib.Path(sys.argv[1])
assert hashlib.sha256(source.read_bytes()).hexdigest()=='d59dcade7af42cb8c41ceeef0678d785a7d7d40defc5af8bd7e8e3a72746c0d1'
target=pathlib.Path(sys.argv[2])
target.mkdir(exist_ok=True)
delta=[]
with zipfile.ZipFile(source) as f:
 for name in f.namelist():
  assert name==pathlib.Path(name).name
  raw=f.read(name)
  if name in ['main.tex','end.tex','laws.tex']:
   x=s=raw.decode()
   if name=='main.tex':
    assert x.count('DRAFT 08')==2
    x=x.replace('DRAFT 08','DRAFT 09')
    old=' Small differences in both initial width and power between trials can reverse its sign.'
    assert x.count(old)==1
    x=x.replace(old,'').replace(' Direct thermal coupling can',' In the baseline model, independent perturbations of initial width and power between trials can reverse the sign of the timing gap on the tested grid. Direct thermal coupling can')
   elif name=='end.tex':
    x=x.replace('This failure persists across smooth absorption laws under the fixed-layer assumptions.',r'This failure persists for smooth absorption laws nonconstant on $[0,0.05]$ under the fixed-layer assumptions of Appendix~\ref{laws}.')
   else:
    x=x.replace('Positive constant absorption removes the thermal dependence for fixed geometry, filter states, width and input.', 'In the baseline width law, positive constant absorption removes thermal dependence at fixed geometry, filter states, width and input.')
   assert s!=x
   delta.extend(difflib.unified_diff(s.splitlines(True),x.splitlines(True),'DRAFT08/'+name,'DRAFT09/'+name))
   raw=x.encode()
  (target/name).write_bytes(raw)
pathlib.Path('editorial.diff').write_text(''.join(delta))

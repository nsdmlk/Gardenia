"""Optional: rebuild only the input rows from the DRAFT08 evidence archive."""
from zipfile import ZipFile
from io import BytesIO
from pathlib import Path
import hashlib,sys
z=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(z).hexdigest()=='e4046a01821a727fb6b5322ea97d09ab3c162573ff2f4296db451b57347d301f'
outer=ZipFile(BytesIO(z))
def get(archive,ending):
 key,=[s for s in archive.namelist() if s.endswith(ending)]
 return archive.read(key)
for a,b in [('initial','initial'),('cells','original')]:
 Path(b+'.csv').write_bytes(get(outer,'S30/'+a+'.csv'))
for number,names in [('07',['S22/data','S22/extra','S23/moving','S23/fem','S27/endpoints']),('29',['gaps'])]:
 inner=ZipFile(BytesIO(get(outer,number+'_Evidence.zip')))
 for n in names: Path(n.split('/')[-1]+'.csv').write_bytes(get(inner,n+'.csv'))
 if number=='07':
  Path('phase.txt').write_bytes(b''.join(x for x in get(inner,'/19-phase/results.txt').splitlines(True) if x.startswith((b'map 5 4 0 0 ',b'map 5 0 0 0 '))))

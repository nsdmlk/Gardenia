import csv,json
from pathlib import Path
from math import isclose,sqrt
here=Path(__file__).resolve().parent
def read(file):
 with (here/file).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def index(file):
 a=read(file)
 d={tuple(float(row[k]) for k in ('w0_m','offset_m','delay_seconds')):row for row in a}
 assert len(a)==len(d)==60
 return d
ref=index('evidence/reference.csv')
ext=index('evidence/extended/table2_comparison.csv')
pub=index('../../src/gardenia/data/table2.csv')
assert ref.keys()==ext.keys()==pub.keys()
for stage in ['study','extended']:
 path=here/'evidence'/stage
 meta=json.loads((path/'metadata.json').read_text())
 assert meta['git_dirty'] is False and meta['git_commit']=='44cf9e7322fabaee5c5a24e0e8957a8922922b8d'
 assert json.loads((path/'summary.json').read_text())['numerical_acceptance']
diff=[]
for key,row in ext.items():
 for branch in 'AB':
  label='t'+branch+'_pub_seconds'
  assert float(pub[key][label])==float(row[label])==float(ref[key][label])
  assert row[branch+'_status']=='event_reached'
  for field in ['_stop_s','_t_post_seconds','_t_event_seconds']:
   k=branch+field
   diff.append(abs(float(row[k])/float(ref[key][k])-1))
assert max(diff)<1e-5
print('max relative discrepancy',max(diff))
for g in read('evidence/extended/groups.csv'):
 for mode in ('post','event'):
  err=[float(v[a+'_t_'+mode+'_seconds'])/float(v['t'+a+'_pub_seconds'])-1 for k,v in ext.items() if k[1:]==(float(g['offset_m']),float(g['delay_seconds'])) for a in 'AB']
  assert len(err)==20 and isclose(100*sqrt(sum(e*e for e in err)/20),float(g['rms_'+mode+'_pct']),abs_tol=1e-9)
h=read('H5.csv')
assert len(h)==370 and sum(v['status']=='ok' for v in h)==356
for v in h:
 if v['parameter']=='base':
  z=ext[float(v['W0_m']),0,0]
  for a in 'AB':assert isclose(float(v['s_'+a]),float(z[a+'_stop_s']),rel_tol=1e-5)
print('OK')

"""Conditional bounds, no automatic physical match. Keep all chosen blocks."""
import csv,sys,math
def analyse(rows):
 assert rows
 cohort={(r['shot'],r['regime'],r['z_m'],r['horizon_s']) for r in rows}
 assert len(cohort)==1 and all(next(iter(cohort))),"use one complete cohort"
 assert len({r['block'] for r in rows})==len(rows)
 bounds=[]
 for r in rows:
  assert r['block'] and r['order'] in ('CH','HC')
  if any(r[k]!='yes' for k in ('reset_verified','input_matched','thermal_contrast_verified','width_valid')):
   raise ValueError('Unverified block. Report the failure; do not drop the block: '+r['block'])
  z,t,a,b,c,d,B=[float(r[k]) for k in 'z_m horizon_s c_lo_s c_hi_s h_lo_s h_hi_s b_pair_s'.split()]
  assert all(math.isfinite(u) for u in [z,t,a,b,c,d,B])
  assert z>0 and t>0 and 0<=a<=b<=t and 0<=c<=d<=t and B>=0
  bounds.append((a-d-B,b-c+B))
 return bounds
if __name__=='__main__':
 if len(sys.argv)>1:
  values=analyse(list(csv.DictReader(open(sys.argv[1]))))
  print('Per-block deterministic bounds (s)',values)
  print('Sample mean bounds, not a population CI',[math.fsum(col)/len(col) for col in zip(*values)])
 else:
  # Algebraic unit tests, not measurements
  row=dict(zip(next(csv.reader(open('pairs_template.csv'))),'s r 1 CH 1 10 6 7 2 3 1 yes yes yes yes'.split(),strict=True))
  assert analyse([row])==[(2,6)]
  assert analyse([dict(row,c_lo_s=0,c_hi_s=10)])==[(-4,9)]
  try: analyse([row,dict(row,shot='other',block='2')])
  except AssertionError:pass
  else:raise AssertionError('cross-shot pooling')
  try: analyse([dict(row,reset_verified='no')])
  except ValueError:pass
  else:raise AssertionError('missing reset')
  print('PASS: matched, censored, mixed-shot refusal and unverified block')

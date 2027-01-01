"""Row-by-row review. No use of the pulse detector or its numeric routines."""
import h5py, io, zipfile, csv, statistics as st
from pathlib import Path
from hashlib import sha256
from math import fsum
with zipfile.ZipFile('input/nelson-v1.zip') as z:
 key,=[n for n in z.namelist() if n.endswith('Fig04.h5')]
 b=z.read(key)
 assert sha256(b).hexdigest()=='55803f149735ef09add7a8fc6da7bf09d47796355ce2fabd38cffa72b8428efd'
with h5py.File(io.BytesIO(b),'r') as f:
 t=list(map(float,f['DATA2/Time [ms]'][:]))
 p=list(map(float,f['DATA2/ECHPWR [MW]'][:]))
 tags=list(map(float,f['DATA5/Time [ms]'][:]))
# Hysteresis, 0.7 MW arming threshold. Integrate by a scalar loop.
starts=[]
armed=False
for i,v in enumerate(p):
 if not 4250<=t[i]<5750:continue
 if v<.7:armed=True
 if armed and v>=1.5:
  starts.append(i)
  armed=False
assert len(starts)==115
rows=list(csv.DictReader(open('cycles.csv')))
empty=0
for a,b,r in zip(starts[:-1],starts[1:],rows,strict=True):
 assert abs(t[a]-float(r['start_ms']))<1e-6 and abs(t[b]-float(r['stop_ms']))<1e-6
 area=.5*fsum((p[j]+p[j+1])*(t[j+1]-t[j]) for j in range(a,b))
 assert abs(area-float(r['int_ECHPWR_MW_ms']))<1e-6
 nt=sum(t[a]<=x<t[b] for x in tags)
 assert nt==int(r['ece_eccd_tags'])
 empty+=nt==0
assert empty==86
assert abs(st.linear_regression(range(115),[t[j] for j in starts]).slope-13)<1e-9
print('PASS: 114 intervals, 86 without ECCD ECE locator, hysteresis and separate integrals')

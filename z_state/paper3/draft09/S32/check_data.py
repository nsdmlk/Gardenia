"""Descriptive timing and coverage audit. Only Fig04 enters the analysis."""
from pathlib import Path
import hashlib, zipfile, json, io, csv, os
os.environ['HDF5_PLUGIN_PATH']=os.devnull
import numpy as np
import h5py
root=Path(__file__).resolve().parent
manifest=json.loads((root/'input/manifest.json').read_text())
raw={}
with zipfile.ZipFile(root/'input/nelson-v1.zip') as z:
 for rec in z.infolist():
  n=Path(rec.filename).name
  size,sha=manifest[n]
  assert rec.file_size==size and n not in raw
  data=z.read(rec)
  assert hashlib.sha256(data).hexdigest()==sha
  raw[n]=data
assert set(raw)==set(manifest) and len(raw)==3
rows=[]
for n in sorted(raw):
 with h5py.File(io.BytesIO(raw[n]),'r') as f:
  no=f['figure_number'][()].decode()
  assert n.endswith('Fig'+no+'.h5')
  for name in sorted(x for x in f if x.startswith('DATA')):
   grp=f[name]
   columns=[k for k in grp if not k.startswith("dataheader")]
   assert len(columns)==2
   lengths=[grp[k].size for k in columns]
   rows.append([no,name,columns[0],lengths[0],columns[1],lengths[1]])
   if len(set(lengths))!=1:print('Unmatched shapes, not used:',rows[-1])
with (root/'schema.csv').open('w',newline='') as f:
 out=csv.writer(f);out.writerow(['fig','group','a','na','b','nb']);out.writerows(rows)
def get(i,k):
 t=f[f'DATA{i}/Time [ms]'][:].astype(float)
 y=f[f'DATA{i}/'+k][:].astype(float)
 assert t.shape==y.shape and np.all(np.diff(t)>0) and np.isfinite(t+y).all()
 a=(t>=4250)&(t<5750)
 print(i,k,len(t),'in window',a.sum(),'median dt ms',np.median(np.diff(t[a])),'zeros',np.sum(y[a]==0))
 return t,y
with h5py.File(io.BytesIO(raw['DIII-D_Nelson_FED_2019_Fig04.h5']),'r') as f:
 t1,amp=get(1,'n=2 amplitude')
 t,p=get(2,'ECHPWR [MW]')
 t3,tor=get(3,'ECCD location [m]')
 t4,mse=get(4,'NTM location [m]')
 t5,ecc=get(5,'ECCD location from ECE [m]')
 t6,ntm=get(6,'NTM location from ECE [m]')
def rises(q):
 k=np.flatnonzero((p[:-1]<q)&(p[1:]>=q))+1
 return k[(t[k]>=4250)&(t[k]<5750)]
for q in (1,1.5,2):
 k=rises(q)
 print('threshold MW',q,len(k),'first, last ms',t[k[0]],t[k[-1]],'dt min median max',np.percentile(np.diff(t[k]),[0,50,100]))
 assert len(k)==115 and abs(np.median(np.diff(t[k]))-13)<.001
k=rises(1.5)
assert np.max(abs(np.diff(t[k])-13))<1e-5
print('period-derived Hz',1000/np.median(np.diff(t[k])))
print('75 Hz minus observed period ms',1000/75-13)
print('114 periods, nominal elapsed minus logged elapsed ms',114*1000/75-(t[k[-1]]-t[k[0]]))
# Independent periodicity check by temporal autocovariance over 11-15 ms lags.
u=p[(t>=4250)&(t<5750)]
u=u-u.mean()
lag=max(range(220,301),key=lambda j:np.corrcoef(u[:-j],u[j:])[0,1])
print('best lag, samples',lag)
assert lag==260
L=(t5>=4250)&(t5<5750)
assert np.max(abs(np.diff(t5[L])-52))<1e-6
print('ECE locator samples per selected cycle (histogram)',np.bincount(np.histogram(t5,t[k])[0]))
print('phase modulo 13 ms',np.percentile((t5[L]-t[k[0]])%13,[0,50,100]))
assert np.histogram(t5,t[k])[0].max()==1
assert sum(np.histogram(t5,t[k])[0]==0)==86
# Integrate the stored trace, not a calibrated plasma power. No zero subtraction.
with (root/'cycles.csv').open('w',newline='') as out:
 w=csv.writer(out);w.writerow(['start_ms','stop_ms','int_ECHPWR_MW_ms','ece_eccd_tags'])
 area=[]
 for a,b in zip(k[:-1],k[1:]):
  area.append(np.trapezoid(p[a:b+1],t[a:b+1]))
  w.writerow([f'{t[a]:.7f}',f'{t[b]:.7f}',f'{area[-1]:.7f}',np.sum((t5>=t[a])&(t5<t[b]))])
print('integral MW ms min median max',np.percentile(area,[0,50,100]))
print('N.B. no width, full temperature, independent resets or inter-clock calibration inferred')
print('PASS')

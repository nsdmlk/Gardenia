"""Replay S25 at +2 mm without writing to archived inputs."""
import os,sys
from pathlib import Path
os.chdir('data');sys.path.insert(0,os.getcwd())
from run import calculate
import csv
for pair in ['B','S22']:
 ref=next(r for r in csv.DictReader(open('results.csv')) if r['pair']==pair and r['off_um']=='2000' and r['name']=='ramp' and r['tag']=='base' and r['N']=='64' and r['method']=='FV')
 for n,m in [(64,'FV'),(128,'FV'),(96,'FD'),(64,'tight')]:
  a=calculate((2000,pair,'ramp','base',n,m))
  tc=a[9];dt=a[19]
  print(pair,n,m,'tc_s',tc,'delta_us',dt*1e6,flush=True)
  assert abs(tc-float(ref['tc_s']))<(.00023 if n!=64 else 1.e-8)
  assert abs(dt-float(ref['diff_s']))<(2e-7 if n!=64 else 1e-9)
print('PASS')

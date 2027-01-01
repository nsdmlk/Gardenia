"""Run from S25 directory in a replay copy. Same command, same widths as main table."""
import csv,sys,os
sys.path.insert(0,os.getcwd())
import run
for pair in ['S22','B']:
 with open('results.csv') as f:
  z=next(z for z in csv.DictReader(f) if z['off_um']=='2000' and z['pair']==pair and z['name']=='ramp' and z['method']=='FV' and z['tag']=='base')
 dt,tc=float(z['diff_s']),float(z['tc_s'])
 print(pair,'ref',tc,dt*1e6,flush=True)
 for n,m in [(128,'FV'),(96,'FD'),(64,'tight')]:
  r=run.calculate([2000,pair,'ramp','base',n,m])
  print(pair,n,m,'tc',r[9],'diff_us',1e6*r[19],'tc_shift_us',1e6*(r[9]-tc),'diff_shift_us',1e6*(r[19]-dt),flush=True)
  assert abs(r[19]-dt)<.001*dt
print('PASS')

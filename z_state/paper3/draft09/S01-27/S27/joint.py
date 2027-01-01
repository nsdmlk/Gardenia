"""Run from S27 with sibling S25 present. No changes to S25."""
import os,sys,csv,itertools,math
from pathlib import Path
from multiprocessing import Pool
here=Path(__file__).resolve().parent
os.chdir(here.parent/'S25')
sys.path.insert(0,os.getcwd())
import run
from scipy.integrate import quad
U=run.U
grid=[(3,1),(400,100)]
schemes=[('FV',64),('FV',128),('FD',96)]
def test(job):
 pair,side,m,n,x,y=job
 off=2000+x/1000
 if pair=='B':
  for h in [-1,1]:run.I[off,h]=run.I[2000,h]
 a=run.case(off,pair,side,'ramp',n,m=='FV',power=1+y/1e6)
 w=U+a[1]*1e-6
 assert .012<w<U and a[2]=='hit' and abs(a[4]-.099*(1+y/1e6))<1e-13
 t=.0531+quad(lambda v:-1/run.f(v),.012,w,epsabs=1e-12,epsrel=1e-12)[0]
 assert abs(t+.5425608390695379-a[3])<1e-9
 return dict(pair=pair,side=side,scheme=m+str(n),x_nm=x,y_ppm=y,Wend_m=w,T12_s=t,T1_s=a[3],incident_s=a[4])
if __name__=='__main__':
 points=sorted(set((i*x,j*y) for x,y in grid for i,j in itertools.product([-1,0,1],repeat=2)))
 jobs=[(p,s,m,n,x,y) for m,n in schemes for p in ['B','S22'] for s in 'CH' for x,y in points]
 with Pool(int(sys.argv[1]) if len(sys.argv)>1 else 2) as pool, open(here/'endpoints.csv','w',newline='') as stream:
  for i,row in enumerate(pool.imap(test,jobs)):
   if not i:wr=csv.DictWriter(stream,fieldnames=row);wr.writeheader()
   wr.writerow(row);stream.flush()
   if (i+1)%68==0:print(i+1,flush=True)
 print('PASS')

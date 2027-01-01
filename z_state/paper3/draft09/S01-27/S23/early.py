from laws import *
import bounds as b, cell,sys,csv
from scipy.special import ndtr
from multiprocessing import Pool
sys.path.insert(0,'TEXTOR-008')
import model as m
from data008 import Trace,FILES,T_ON,T_OFF
orig=b.controls
def samples(N,*args):
 rows,info=orig(N,*args)
 u=np.zeros(N);u[0]=1
 v=np.zeros(N);v[:3]=[.002,.003,-.005]
 return np.vstack([rows[[3,4]],u-v,u+v]),info
b.controls=cell.controls=samples
cell.pairs=[('S03',0,1),('S02',2,3)]
def early(name):
 data=[]
 for n in [36,72]:
  F=Law(name)
  b.F,b.F1=F,F.df
  rows,_,sol=b.solve(N=n,method='BDF')
  x=b.evaluate(sol,[.1,1,5])
  _,B,w,g=b.grid(n,400)
  A=(w*g)@F(B@rows.T*.05)
  for label,i,j in cell.pairs:
   data.append([name,label,'Galerkin',n,0,F.max,A[j]-A[i],*((x[j]-x[i])*1e9)])
 for n,steps in [(128,1000),(512,4000)]:
  F=Law(name)
  cell.F=F
  y=cell.run(n,steps)
  for label,i,j in cell.pairs:
   data.append([name,label,'cell',n,steps,F.max,'',*[-v['gap_nm'] for v in y if v['group']==label]])
 return data
def timing(src):
 tr=Trace(src)
 data=[]
 for n,dt in [(48,.0125),(96,.00625)]:
  cold=m.advance(tr,'off',[.30,.39],beam=.01904,n=n,dt=dt,end=11)
  off=np.linalg.norm(8*(m.observe(cold,T_OFF,.2)[0]-m.observe(cold,T_OFF)[1]))
  for name in laws:
   F=Law(name)
   m.phi=F
   hot=m.advance(tr,'on',.30,q=2.8,n=n,dt=dt,end=21)
   on=np.linalg.norm(100*(m.observe(hot,T_ON,.2)[0]-m.observe(hot,T_ON)[0]))
   data.append([src,n,name,F.max,off,on,ndtr(-1.644853626951473+off/.2),ndtr(-1.644853626951473+np.hypot(on,off)/.2)])
 return data
if __name__=='__main__':
 with Pool(3) as p:
  for f,header,job,xx in [('early','law pair method n steps max_eval dA0 nm_0.1 nm_1 nm_5',early,laws),('timing','trace n law max_eval cool_pp heat_pp power_cool power_shared',timing,FILES)]:
   with open(f+'.csv','w') as out:
    writer=csv.writer(out)
    writer.writerow(header.split())
    for rows in p.imap(job,xx):writer.writerows(rows);out.flush()

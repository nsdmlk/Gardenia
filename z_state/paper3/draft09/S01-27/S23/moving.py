from laws import *
import run,scaled,csv,sys
from scipy.special import ndtr
from multiprocessing import Pool
def calc(args):
 name,R,fv,n=args
 F=Law(name)
 run.F=scaled.F=F
 m='FV' if fv else 'FD'
 if R==-1:
  def root(h):return scaled.root(n,m,10,120,h,1.98*(1.01-.02*h),D=(.1,.25,.25))[0]
  def trial(w,h,p):return scaled.trial(n,m,10,120,w,h,1.98*p,D=(.1,.25,.25))
 else:
  def root(h):return run.root(n,fv,R,h,.1)[0]
  def trial(w,h,p):return run.trial(n,fv,R,w,h,p)
 c,h=root(False),root(True)
 # fixed diagnostic width across laws, chosen a priori from G8
 w={-1:5612.,0:5612.,100:5606.500648419364,1000:5460.}[R]
 rows=[trial(w,j,p) for j in [False,True] for p in (.99,1,1.01)]
 cc=max(r[1] for r in rows[:3])
 hh=min(r[1] for r in rows[3:])
 def delay(hot):
  if R!=-1:return run.delay(n,fv,R,hot,.1)[0]
  o,_=trial(3000,hot,1)
  assert o<0
  return run.quad(lambda y:-1/run.f(y),.001,run.U+o*1e-9,epsrel=1e-10)[0]+.00214
 tc,th=delay(False),delay(True)
 return [name,R,m,n,c,h,h-c,w,cc,hh,hh-cc,100*ndtr((.20-(hh-cc))/.45),tc,th,(tc-th)*1e3,F.max]+[a for r in rows for a in r]
if __name__=='__main__':
 work=[(law,R,fv,n) for fv,n in [(1,96),(1,48),(0,96),(1,192)] for R in [0,100,-1,1000] for law in laws if (R!=1000 or law in ('G8','exp','linear','G12','sat')) and ((fv and n<=96) or law in ('G8','linear','exp','sat','G12'))]
 with open('moving.csv','w') as f,Pool(int(sys.argv[1]) if len(sys.argv)>1 else 3) as pool:
  wr=csv.writer(f)
  wr.writerow('law R method n cold_nm hot_nm gap_nm off_nm c_pp h_pp gap_pp risk_up_pct tc_s th_s dt_ms max_eval'.split()+[j+p+k for j in ['c','h'] for p in ['99','100','101'] for k in ['_end_nm','_pp']])
  for r in pool.imap(calc,work):
   wr.writerow(r);f.flush()


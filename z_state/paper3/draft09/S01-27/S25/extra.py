"""Exploratory checks following the high temperatures in main run."""
import run,csv
from multiprocessing import Pool
orig=run.prog
def prog(s):
 if s=='weak':return [(100,0,1),(99900,1,1),(100,1,0)]
 return orig(s)
run.prog=prog
run.cases['weak']=dict(power=.4/1.98)
def work():
 for profile in ['S22','B']:
  for met,n in [('FV',64),('FD',96)]:
   for name in ['weak','rise']:yield (500,profile,name,'weak',n,met)
 for tag in list(run.cases)[1:-1]:yield (500,'B','ramp',tag,64,'FV')
if __name__=='__main__':
 with Pool(4) as p,open('extra.csv','w') as f:
  with open('results.csv') as r:f.write(r.readline())
  for row in p.imap(run.calculate,work()):csv.writer(f).writerow(row);f.flush()

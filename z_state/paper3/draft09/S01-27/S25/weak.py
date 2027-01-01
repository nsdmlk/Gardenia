import extra,run,csv
from multiprocessing import Pool
def test(t):
 n,fv,s=t
 a=run.case(500,'B',s,'rise',n,fv,power=.4/1.98,tight=True)
 return [n,'FV' if fv else 'FD',s,a[3],a[4],a[5]]
if __name__=='__main__':
 with open('tight.csv','w') as fp, Pool(6) as pool:
  w=csv.writer(fp); w.writerow('N scheme side t_s inc_s abs_s'.split())
  for row in pool.imap(test,[(n,fv,s) for n,fv in [(64,True),(128,True),(96,False)] for s in ['C','H']]):
   w.writerow(row);fp.flush()

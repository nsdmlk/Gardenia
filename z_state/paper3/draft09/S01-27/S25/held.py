from run import *
if __name__=='__main__':
 tasks=[(500,pair,'rise',tag,64,'FV') for pair in ['S22','B'] for tag in ['mre-0.001','mre0.001','p99','p101','chi_high','miss5','fast','slow']]
 with Pool(4) as pool,open('stress.csv','w') as out:
  with open("results.csv") as r:out.write(r.readline())
  for row in pool.imap(calculate,tasks):csv.writer(out).writerow(row);out.flush()

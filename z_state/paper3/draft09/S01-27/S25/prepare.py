import prep,numpy as np,csv
from sim import U
def make(off):
 prep.U=U+off*1e-6
 eps=.05
 par=prep.shoot(eps)
 runs=[prep.run('B',eps,80,False,s,par,.5) for s in [-1,1]]
 rows=[]
 for sign,(a,t,c,m) in zip([-1,1],runs):
  x=np.linspace(0,1,2001);k=(np.arange(len(m))+.5)*np.pi
  grad=np.max(abs((k*m)@np.sin(np.outer(k,x))))*2/prep.U
  assert max(abs(a[:2]-runs[0][0][:2]))<1e-8 and abs(a[2])<.0001 and grad<1.8
  rows.append([off,sign,*par,grad,max(t[:2020,0]),*a,*m])
 return rows
if __name__=='__main__':
 from multiprocessing import Pool
 with Pool(4) as pool,open('initial.csv','w') as f:
  out=csv.writer(f)
  out.writerow('off sign alpha x_nm grad pmax j J residual_nm A peak mean'.split()+['m'+str(i) for i in range(80)])
  for rows in pool.imap(make,[3,30,100,500,1000,2000]):
   out.writerows(rows); f.flush()
   print([r[:12] for r in rows])


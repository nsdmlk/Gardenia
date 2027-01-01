import run as r
import csv
from math import exp,log
original=r.solve_ivp
def solve(*a,**kwargs):
 if tight:
  kwargs.update(max_step=step*1e-6 if len(a[2])>4 else 5e-6,rtol=3e-11,atol=kwargs['atol']/100)
 return original(*a,**kwargs)
r.solve_ivp=solve
with open('time.csv','w') as out:
 wr=csv.writer(out)
 wr.writerow('R off_nm method mesh step_us max_lit_step_us cold_s hot_s diff_ms percentage'.replace('step_us ','tight ',1).split())
 for R in [0,100,300,1000]:
  for fv,n,tight,step,off in [(1,192,False,0,3000),(1,192,True,1,3000),(1,384,True,.5,3000),(0,192,True,1,3000),(1,96,True,1,0),(1,96,True,1,1000),(1,96,True,1,4000)]:
   times=[]
   for hot in [False,True]:
    o,_=r.trial(n,fv,R,off,hot,1,.1)
    assert o<0
    # integrate in log distance to the unstable root
    t=r.quad(lambda z:-exp(z)/r.f(r.U-exp(z)),log(-o*1e-9),log(r.U-.001),epsabs=1e-9,epsrel=1e-10)[0]
    times.append(t+(3000+sum(a for a,b,c in r.program(R)))*1e-6)
   a,b=times
   wr.writerow([R,off,'FV' if fv else 'FD',n,tight,step,a,b,1000*(a-b),100*(a-b)/a]);out.flush()

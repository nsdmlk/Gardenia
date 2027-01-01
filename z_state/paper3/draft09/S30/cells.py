"""Exact integer lower Darboux sums. All noninteger scales are explicit."""
from math import isqrt
from functools import lru_cache
import csv
S=10**15
def up(a,b): return -((-a)//b)
def mul(a,b): return a*b//S
def exp_lower(x):
 # x/S >=0. Lower bound for S*exp(x/S).
 assert x>=0
 v=S;t=S
 for k in range(1,27):
  t=t*x//(k*S);v+=t
 return v
@lru_cache(None)
def response(iz):
 # z=iz/10^6. P(z)/B down; (1+z)^(3/2) up.
 z=iz*(S//10**6)
 assert 0<=z<=S//3
 gain=exp_lower(exp_lower(8*z))
 # B < .632121
 low=(S-up(S*S,gain))*10**6//632121
 high=up((S+z)*(isqrt((S+z)*S)+1),S)
 return low,high
def H(w,i,n,upper):
 # Length unit 1/(2*n) micrometres. w in whole micrometres.
 # s=a*(1-i/n), r=a-s. e bracket for U/8 in micrometres.
 a=w*n;r=w*i;d=19040*2*n
 e=(2064 if upper else 2063)*2*n
 l=max(r,a-e)
 def moment(p):return 10*(a**p-r**p)+30*(a**p-l**p)
 # c = 88/100 or 1.  H=moment2/2-c*moment4/(12*d^2), in grid length^2
 return (600*d*d*moment(2)-(88 if upper else 100)*moment(4),
         1200*d*d*(2*n*10**6)**2)
def lower_kernel(q):
 # q>=u in S units; degree 5 lower bound exp(-q)
 return S-q+q*q//(2*S)-up(q**3,6*S**2)+q**4//(24*S**3)-up(q**5,120*S**4)
levels=[(0,20000),(80,22000),(120,23000),(145,24000)]
def run(n=256,step=40):
 assert 3600%step==0
 rows=[]
 for w in range(15000,18600,step):
  v=w+step
  # K(w) w/(sqrt(pi) d)=L0*(.102+.07*y-.021*y^2); y=w/d
  low=constant*(102*19040**2+70*19040*w-21*w*w)//(1000*19040**2)
  sums=[0]*4
  for i in range(n):
   g=mul(low,lower_kernel(up(S*(v*(i+1))**2,(2*n*19040)**2)))
   num,den=H(v,i,n,True)
   ph,dh=response(up(263*num*10**6,den))
   num,den=H(w,i+1,n,False)
   for j,(c,ls) in enumerate(levels):
    pl,dl=response(c*num*10**6//den)
    sums[j]+=min(g*ph-ls*(S//10**6)*dh,g*pl-ls*(S//10**6)*dl)
  for j,(c,L) in enumerate(levels):
   rows.append((w,v,c,L,sums[j]//(n*S))) # integer in 1e-15 m/s
 for c,L in levels:
  z=min((m,w,v) for w,v,t,l,m in rows if c==t)
  print(c,L,'minimum certified surplus (1e-15 m/s) and W bin (um)',z)
  assert z[0]>0
 return rows
if __name__=='__main__':
 from params import constant
 rows=run()
 with open('cells.csv','w',newline='') as stream:
  out=csv.writer(stream);out.writerow(['Wlo_um','Whi_um','lower_multiplier','L_um_s','surplus_1e-15_m_s']);out.writerows(rows)
 print('PASS')

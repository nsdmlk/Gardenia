"""Independent audit. Run from the directory containing the four input CSVs."""
import csv, math
import numpy as np
from scipy.special import ndtr, erfc
from scipy.integrate import quad
from scipy.optimize import brentq

def save(file,columns,values):
 with open(file+'.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow(columns.split());w.writerows(values)

# Conditioning on positive T. Omitted integration tails <= N * 2 Phi(-12).
def cdf(p,n,s,selection):
 # p is a fraction. In split search n/2 points are used per extremum.
 k=n if selection=='same' else n//2
 def integ(z):
  x=z+(1+s*z)*p/s
  if selection=='same':
   term=(ndtr(-z)-ndtr(-x))**(k-1)
  else:term=ndtr(-z)**(k-1)*(ndtr(x)-ndtr(-1/s))**k
  return k*math.exp(-z*z/2)/math.sqrt(2*math.pi)*term
 return quad(integ,-12,12,epsabs=2e-13,epsrel=2e-12,points=[-4,-2,0,2])[0]/ndtr(1/s)**n
rows=[]
for v in csv.DictReader(open('noise.csv')):
 n=int(v['N']);s=float(v['sigma'])
 for sel in ('same','split'):
  med=100*brentq(lambda p:cdf(p,n,s,sel)-.5,0,.4)
  tail=1-cdf(.05,n,s,sel)
  rows.append([v['case'],n,s,sel,med,tail,med-float(v['median']) if sel=='same' else '',tail-float(v['prob_ge5']) if sel=='same' else ''])
  if n==100 or (v['case']=='single' and n==8): print(v['case'],n,sel,round(med,5),round(tail,7))
print('Largest differences from Monte Carlo, pp and probability',np.max(np.abs([r[-2:] for r in rows if r[3]=='same']),axis=0))
save('exact','case n sigma selection median_pct prob_ge5 delta_vs_MC_pp delta_vs_MC_prob',rows)

# D in mm^2/ms, time in ms. Integrate Dirichlet kernel by images, not eigenmodes.
D=124.7**2/math.pi**2
Fmin=-math.expm1(-1)
def response(t,W,d,K=12):
 if t<=0:return 0.
 L=W/2
 def H(x):
  z=abs(x)/math.sqrt(4*D*t)
  return math.sqrt(t/(math.pi*D))*math.exp(-z*z)-abs(x)*erfc(z)/(2*D)
 def integrate(fn):
  return quad(lambda x:math.exp(-(x/d)**2)*fn(x),0,L,epsabs=1e-12,epsrel=1e-12)[0]
 steady=integrate(lambda x:(L-x)/(2*D))
 return integrate(lambda x:sum((-1.)**j*H(x+j*W) for j in range(-K,K+1)))/steady
gaps=[];out=[]
for r in csv.DictReader(open('rise_bounds.csv')):
 W,d,t=map(float,[r['W_mm'],r['d_mm'],r['t_ms']])
 x=Fmin*response(t-2,W,d)
 gaps.append(abs(x-float(r['min_any_2ms'])))
 assert abs(x-Fmin*response(t-2,W,d,8))<1e-10
 if t!=4:continue
 for file in ['before','fig93_0']:
  u,y=np.loadtxt(file+'.csv',delimiter=',',skiprows=1).T[:2]
  B=np.median(np.interp(np.arange(-46,-3,2),u,y))
  M=y[(u>=0)&(u<=20)].max()
  for shift in [-1,0,1]:
   observed=(np.interp(t+shift,u,y)-B)/(M-B)
   lag=t-brentq(lambda a:Fmin*response(a,W,d)-observed,0,4)
   out.append([file,W,d,t,shift,B,M,observed,x,x-observed,lag])
   if W==125 and d==19.04:print(file,shift,round(observed,4),round(x,5),round(lag,4))
print('largest absolute kernel discrepancy',max(gaps))
assert max(gaps)<1e-6
save('bound_check','trace W_mm d_mm t_ms reading_shift_ms B M observed lower_bound gap required_support_ms',out)

# Worst-case bounded readout errors. Errors can affect B, M and Y independently.
res=[]
for file in ['before','fig93_0']:
 u,y=np.loadtxt(file+'.csv',delimiter=',',skiprows=1).T[:2]
 B=np.median(np.interp(np.arange(-46,-3,2),u,y))
 M=y[(u>=0)&(u<=20)].max()
 lower=min(row[8] for row in out if row[0]==file)
 for shift in [0,1]:
  Y=np.interp(4+shift,u,y)
  v=Y/M
  m=(1-lower)*B+lower*M-Y
  print(file,shift,'raw',v,'conditional margin (pp)',100*m,'eps(pp)',50*max(m,0),'unsub margin',100*(lower*M-Y))
  res.append([file,shift,Y,M,B,v,lower,100*m,50*max(m,0),100*(lower*M-Y)])
save('sensitivity','trace shift_ms Y M B Y_over_M bound margin_pp min_sup_error_pp no_subtraction_margin_pp',res)


"""No fitted diagnostic or shot noise. Usage: python decisions.py."""
from math import ceil,hypot,sqrt,isclose
from statistics import NormalDist
from itertools import product
import csv
N=NormalDist()
def crossing(lo,hi,vmin): # branch time error, given monotone speed in width band
 assert lo>=0 and hi>=0 and vmin>0
 return lo+hi/vmin
def mean_limits(dbar,bias,se,alpha=.05): # two one-sided bounds, NOT a joint 95% interval
 assert se>=0 and bias>=0 and 0<alpha<.5
 radius=bias+N.inv_cdf(1-alpha)*se
 return dbar-radius,dbar+radius
def required(delta,bias,sigma,alpha=.05,beta=.05):
 assert delta>0 and bias>=0 and sigma>0
 if delta<=2*bias:return None
 q=(N.inv_cdf(1-alpha)+N.inv_cdf(1-beta))*sigma/(delta-2*bias)
 return ceil(q*q)
def verify(delta,b,sig):
 n=required(delta,b,sig)
 if n is None:return
 # exact worst Gaussian power at the alternative
 def power(m):return N.cdf((delta-2*b)*sqrt(m)/sig-N.inv_cdf(.95))
 assert power(n)>=.95 and (n==1 or power(n-1)<.95)
def evaluate():
 # Nominal S27 trials only. Values in microseconds.
 rows=list(csv.DictReader(open('S27_input.csv')))
 for pair in ['B','S22']:
  vals={(r['side'],int(r['x_nm']),int(r['y_ppm'])):float(r['T12_s']) for r in rows if r['pair']==pair and r['scheme']=='FV64'}
  delta=(vals['C',0,0]-vals['H',0,0])*1e6
  r,s=(3,1) if pair=='B' else (400,100)
  def minimum(rx,sy,shared):
   keys=list(product((-rx,0,rx),(-sy,0,sy)))
   return min((vals['C',*a]-vals['H',*b])*1e6 for a in keys for b in keys if not shared or a==b)
  gaps=[minimum(r,s,True),minimum(r,0,False),minimum(0,s,False),minimum(r,s,False)]
  print(pair,'nominal us',delta,'clock only ceiling per branch us',delta/2)
  print('min shared, x, y, xy us',gaps)
  assert min(gaps[:3])>0>gaps[-1]
  print('delta/2 bias boundary for uniform 95/95 design (us)',delta/2)
 for ratio in (0,.1,.25,.5):
  for u in (1.,2.):
   n=required(1,ratio,u)
   verify(1,ratio,u)
   print('b/delta',ratio,'sigma/delta',u,'n',n,'wrong sign probability of one pair',N.cdf((ratio-1)/u))
   if ratio==.5:assert n is None
 assert required(1,0,1)==11 and required(1,.25,1)==44
 assert mean_limits(1,.5,.3)[0]>0 and mean_limits(1,.5,.31)[0]<0
 assert isclose(crossing(1,2,4),1.5)
 print('PASS')
if __name__=='__main__':evaluate()

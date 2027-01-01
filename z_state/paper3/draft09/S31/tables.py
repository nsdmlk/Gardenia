"""Numerical consistency checks, not interval integration of a PDE."""
from math import erfc,sqrt,log,exp,pi,factorial
import csv,itertools
def read(path,**kw):
 with open(path+'.csv') as f:
  return [r for r in csv.DictReader(f) if all(r[k]==str(v) for k,v in kw.items())]
def phi(x):return .5*erfc(-x/sqrt(2))
def risk(d):return 100*phi((.2-d)/.45)
def check(values,s):
 print(*values)
 assert [round(v,len(a.partition('.')[2])) for v,a in zip(values,s.split(),strict=True)]==list(map(float,s.split())),s
for r,line in zip(read('data',core='0.1',method='FV',N=192),
 ['18.323 18.148 174.5 0.95 58.09','18.326 18.160 166.0 0.91 49.34','18.354 18.222 131.5 0.72 13.96','18.421 18.364 57.7 0.31 -57.46'],strict=True):
 a,b,c,h=[float(r[k]) for k in ('tc_s','th_s','cold_nm','hot_nm')]
 assert min(c,h)>5000
 check([a,b,(a-b)*1e3,100*(a-b)/a,h-c],line)
r=read('extra',R=100,fall=100,method='FV',N=96)
assert len(r)==3
check([risk(min(float(i['hot_pp']) for i in r)-max(float(i['cold_pp']) for i in r))],'5.0444')
for laws,line in zip([['G8'],['linear'],['exp'],['linear','exp']],['0.93825 5.0446 5.0447','0.94050 4.9928 4.9929','0.97591 4.2331 4.2332','0.93474 5.1260 5.1262']):
 ds=[]
 for path,kw,s in [('moving',dict(method='FV',R=100),'_pp'),('fem',{},'')]:
  r=[a for a in read(path,n=192,**kw) if a['law'] in laws]
  assert len(r)==len(laws)
  H,C=[f((float(a[b+str(k)+s]),a['law']) for a in r for k in [99,100,101]) for f,b in [(min,'h'),(max,'c')]]
  if len(laws)==2:assert (H[1],C[1])==('linear','exp')
  ds.append(H[0]-C[0])
 check([ds[0],risk(ds[0]),risk(ds[1])],line)
def gaps(pair,x,y,method):
 def times(side):return {(int(a['x_nm']),int(a['y_ppm'])):float(a['T12_s']) for a in read('endpoints',pair=pair,side=side,scheme=method)}
 C,H=map(times,'CH')
 keys=list(itertools.product([-x,0,x],[-y,0,y]))
 A=[((C[c]-H[h])*1e6,c,h) for c in keys for h in keys]
 assert min(A)[1:]==((-x,y),(x,-y))
 return [min(t for t,c,h in A if cond(c,h)) for cond in [lambda c,h:c==h,lambda c,h:c[1]==h[1]==0,lambda c,h:c[0]==h[0]==0,lambda c,h:True]]
for pair,x,y,line in [('B',3,1,'18.81 6.74 4.81 -7.27'),('B',400,100,'18.80 -1591 -1382 -2992'),('S22',3,1,'2448.83 2436.78 2434.85 2422.78'),('S22',400,100,'2446.81 839.61 1048.99 -560.25')]:
 a=gaps(pair,x,y,'FV64')
 check(a,line)
 r=[i for i in read('endpoints',pair=pair,scheme='FV64',x_nm=0,y_ppm=0)]
 t=sum(float(i['T12_s'])*(1 if i['side']=='C' else -1) for i in r)*1e6
 assert abs(a[3]+t-a[1]-a[2])<.001
 if a[1]>0>a[3]:
  check([gaps(pair,x,y,k)[3] for k in ('FV128','FD96')],'-7.266 -7.266' if pair=='B' else '-560.30 -560.33')
for pair in ('B','S22'):
 r,=read('gaps',method='FV128',model='RO',pair=pair)
 d=(float(r['C12_s'])-float(r['H12_s']))*1e6
 assert abs(d-float(r['late_gap_us']))<1.e-6
 check([d,d-float(r['early_gap_us'])],'20.22 0.102' if pair=='B' else '2580.8 3.34')
Z=.016539; tau=Z**2/(pi*pi*.4);beta=min(1,2*Z/(pi*sqrt(2*pi)*.015/sqrt(8*log(2))))
P=.095*4.365363490834583*1.e-5*(1-exp(-1)+.03)/(.03*sqrt(pi))
D=sqrt(3e8)*(beta*.0072*sqrt(tau/2)+3*P*sqrt(1.e-5+8*tau/pi**2))
print('D, error',D,phi(-D/2))
assert D<.506 and phi(-.506/2)>.4
v=3.77122**2/2; z=-log(.05)
miss=sum(exp(-v)*v**i/factorial(i)*(1-exp(-z)*sum(z**j/factorial(j) for j in range(i+1))) for i in range(70))-(2*phi(.013919/2)-1)
external=phi(1.644853627+.05665-3.4238)
print('phase lower, external',miss,external)
assert abs(miss-.06255)<.00001 and external<.0426
check([float(s.split()[9]) for s in open('phase.txt')],'0.03943 0.06906')
print('PASS')

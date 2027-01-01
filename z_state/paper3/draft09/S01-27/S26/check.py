"""S26. SI except as labelled. Run from this directory, no network."""
from data.sim import U,f,k,q,d,r,coef
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq
import numpy as np,csv
from pathlib import Path
def rows(file):return list(csv.DictReader(open('data/'+file+'.csv')))
def save(name,ls):
 with open(name+'.csv','w',newline='') as out:
  w=csv.DictWriter(out,fieldnames=list(ls[0])); w.writeheader();w.writerows(ls)
e=.0531;z=.012
def I(a,b):return quad(lambda x:-1/f(x),a,b,epsabs=1e-14,epsrel=2e-12)[0]
def lim(t):
 if t<=0:return 0.
 return 1e9*brentq(lambda b:I(z-b,z+b)-t,0,.0005,xtol=1e-17)
print('U m, f(12mm), fprime(U)',U,f(z),(f(U+1e-8)-f(U-1e-8))/2e-8)
out=[];err=[]
for l in rows('results'):
 if (l['name'],l['tag'],l['method'],l['N'])!=('ramp','base','FV','64'):continue
 C,H=[U+float(l['rem'+i+'_um'])*1e-6 for i in 'CH']
 assert z+.0005<H<C<U and float(l['incC_s'])==float(l['incH_s'])==.099
 D=I(H,C);tc=e+I(z,C);th=e+I(z,H)
 assert abs(tc-th-D)<1e-12 and abs(D-float(l['diff_s']))<1e-11
 for x,s,t in [(C,'tc_s',tc),(H,'th_s',th)]:
  assert abs(t+I(.001,z)-float(l[s]))<1e-10
  def hit(t,y):return y[0]-z
  hit.terminal=True
  sol=solve_ivp(lambda t,y:f(y),(e,10),[x],events=hit,method='DOP853',rtol=1e-13,atol=1e-16,max_step=.05)
  assert sol.status==1
  err.append(abs(sol.t[-1]-t))
 out.append(dict(x_um=int(l['off_um']),pair=l['pair'],C_mm=C*1000,H_mm=H*1000,tc12_s=tc,th12_s=th,tc1_s=l['tc_s'],delta_us=D*1e6,relative12_pct=100*D/tc,b_nm=lim(D),b_round_nm=lim(D-.001),max_theta=l['maxH']))
 print(l['pair'],l['off_um'],*(round(out[-1][a],6) for a in ('tc12_s','delta_us','b_nm','b_round_nm')),l['maxH'][:6])
assert len(out)==12 and max(err)<1e-9
save('crossings',out)
print('max IVP discrepancy s',max(err),'common delay s',I(.001,z))
print('U shifts um',[(brentq(lambda w:f(w)-3*coef*a/r,.016,.017,xtol=1e-17)-U)*1e6 for a in [-.001,.001]])
ps={x['tag']:x for x in rows('extra') if x['pair']=='B' and x['off_um']=='500' and x['name']=='ramp'}
assert float(ps['p101']['tc_s'])<float(ps['p99']['th_s'])
print('power cross-test gap in ms',1e3*(float(ps['p101']['tc_s'])-float(ps['p99']['th_s'])))
g=[]
for W in [U,U+.002]:
 a=U/(4*W)
 fun=lambda h:np.cos((1-a)*h)*np.cos(2*a*h)-2*np.sin((1-a)*h)*np.sin(2*a*h)
 h=brentq(fun,0,np.pi/2)
 t=W**2/(np.pi**2*.1);te=W**2/(.4*h*h)
 g.append(dict(W_mm=W*1000,beam_ratio=W/(2*d),layer_fraction=a,h=h,t0_ms=t*1000,te_ms=te*1000,drive=te*q*1.98/(np.sqrt(np.pi)*d),pulse=.0501/te,slow=15200*te,fast=88400*te,mre=(f(U+1e-8)-f(U-1e-8))/2e-8*te,K=te*k(W)/W))
 print([round(x,6) for x in g[-1].values()])
save('groups',g)
print('FWHM mm',2*np.sqrt(np.log(2))*d*1e3,'d TEXTOR mm',15/(2*np.sqrt(np.log(2))))
for w,c in [(.06,1),(.06,1.5),(.11,.4)]:
 print(w,c,'ms for D=chi and D=2chi/3',1e3*w*w/(np.pi**2*c)*np.array([1,1.5]))
a0=[float(x['peak']) for x in rows('initial') if x['off']=='2000']
print('B peak difference, eV illustrative',np.ptp(a0),2700*np.ptp(a0))
def load(n):
 t,y=np.loadtxt('data/'+n+'.csv',delimiter=',',skiprows=1).T[:2]
 assert np.all(np.diff(t)>0)
 return lambda x:np.interp(x,t,y,left=np.nan,right=np.nan)
def med(y,a,b):return np.median(y(np.arange(a,b+1,2)))
def half(y,a,b,last):
 t=np.arange(0,last+.01,.01);v=(y(t)-a)/(b-a)-.5
 i=np.flatnonzero(v>=0)[0]
 assert i>0
 return brentq(lambda x:y(x)-.5*(a+b),t[i-1],t[i])
series=[]
for label,names in [('thesis',['fig93_'+str(i) for i in range(4)]),('archive','before peak width_on width'.split())]:
 on,off,width,back=map(load,names)
 for shift in [0,-1,1]:
  A,B=med(on,-40+shift,-4+shift),med(on,8+shift,20+shift)
  C,D=med(off,-10+shift,-2+shift),med(off,10+shift,30+shift)
  E,F=med(width,-40+shift,-4+shift),med(width,90+shift,140+shift)
  ser=dict(source=label,window_shift_ms=shift,on_lo=A,on_hi=B,on50_ms=half(on,A,B,40),off_hi=C,off_lo=D,off50_ms=half(off,C,D,40),off50_zero_ms=half(off,C,0,40),Wpre_mm=E*1e3,Wlate_mm=F*1e3,width50_ms=half(width,E,F,145),Wpreoff_mm=1e3*med(back,-10+shift,-2+shift))
  print(label,[round(x,5) for x in list(ser.values())[1:]])
  series.append(ser)
save('curves',series)
print('PASS')

import numpy as np, math,csv
from scipy.special import erf, expit
def write(name,cols,rows):
 with open(name+'.csv','w',newline='') as f:
  c=csv.writer(f);c.writerow(cols.split());c.writerows(rows)
# Gaussian centered at 0. W <=125 mm; W >=115, d <=19.04.
tau=(125/124.7)**2
m=1-np.exp(-1)
a=erf(115/(np.pi*19.04))
def survival(s):
 s=np.asarray(s);res=np.ones_like(s,dtype=float);ok=s>0
 z=s[ok]
 res[ok]=np.minimum(1,4/(np.pi*a)*np.exp(-z)+2*np.exp(-9*z)/(-np.expm1(-16*z)))
 return res
def F(v):return -np.expm1(-np.exp(np.minimum(v,10)))
def lower(step,n,stop=5):
 # 8U intervals j/n; at v>=4 use F(v)<=1
 x=np.arange(4*n+1)/n
 den=F(x+1/n);den[-1]=1
 times=np.arange(int(stop/step)+1)*step
 mass=-np.diff(survival(times))
 assert min(mass)>=0
 c=np.zeros_like(times);ratio=np.zeros_like(times)
 for k in range(len(times)):
  c[k]=mass[:k]@ratio[:k][::-1]
  ratio[k]=max(m+(1-m)*c[k],np.min(F(x*c[k])/den))
 assert min(np.diff(c))>=-1e-13
 return times*tau,c
print('a tau, synchronous',a,tau,m*(1-survival(np.array([2/tau]))))
for dt,n in [(.02,32),(.01,64),(.005,128),(.002,256),(.001,512)]:
 ts,c=lower(dt,n)
 def bound(s):return c[max(0,np.searchsorted(ts,s,side='right')-1)]
 print(dt,n,[round(bound(t),6) for t in [1,1.5,2,3,4]])
write('envelope','lag_ms lower',zip(ts,c))
obs=[]
for f in ['before','fig93_0']:
 t,y=np.loadtxt(f+'.csv',delimiter=',',skiprows=1).T[:2]
 B=np.median(np.interp(np.arange(-46,-3,2),t,y))
 P=np.max(y[(t>=0)&(t<=20)])
 for shift in [0,.5,1,1.5,2]:
  Y=np.interp(4+shift,t,y)
  for mode,E in [('edge',0),('baseline',B)]:
   r=bound(2)
   v=r*P-(1-r)*E/(1+E)
   gap=v-Y
   rows=[f,mode,shift,B,P,Y,r,v,gap, (r*P-Y)/(1-r-r*P+Y)]
   obs.append(rows)
   print(f,mode,shift,'expected min',round(v,4),'excess',round(gap,4),'Ecrit',round(rows[-1],5))
write('limits','trace anchor shift_ms B P Y c minimum margin Ecrit',obs)

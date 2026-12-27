"""Test all earlier/later pairs on 2 ms grids. Observations in fractional units."""
import numpy as np,csv
rates=np.genfromtxt('envelope.csv',delimiter=',',names=True)
def test(t,v,curve):
 i,j=np.triu_indices(len(v),1)
 # microseconds, multiples of 2ms means all pairs have disjoint interiors
 k=(np.maximum(0,t[i]-2000)*1247**2)//1250**2
 c=curve[np.minimum(k,len(curve)-1)]
 d=c*(1+v[j])-(1+v[i])
 eps=max(0,max(d/(1+c)))
 error=max(0,max((np.sqrt(c*(1+v[j])/(1+v[i]))-1)/(np.sqrt(c*(1+v[j])/(1+v[i]))+1)))
 # Construct a feasible set of ratios at sup-norm distance eps.
 z=1+v-eps
 sol=np.maximum(1,z)
 np.maximum.at(sol,i,c*z[j])
 assert np.all(sol[i]>=c*sol[j]-1e-13) and np.max(abs(sol-1-v))<=eps+1e-13
 a=np.argmax(d/(1+c))
 return (eps*100,error*100,t[i[a]]/1000,t[j[a]]/1000)
rows=[]
for file in ['before','fig93_0']:
 x,y=np.loadtxt(file+'.csv',delimiter=',',skiprows=1).T[:2]
 for cp in ['old100','new']:
  for shift in [-1000,0,1000,2000]:
   temp=[]
   for phi in range(0,2000,10):
    ts=np.arange(2000+phi,19001,2000)
    assert np.all(np.diff(ts)==2000)
    ts=ts[ts+shift<=20000]
    assert min(np.diff(ts))==2000
    vals=np.interp((ts+shift)/1000,x,y)
    item=test(ts,vals,rates[cp]);temp.append(item)
    rows.append((file,cp,shift/1000,phi/1000,*item))
   z=np.array(temp)
   print(file,cp,shift,'pp min median max',np.round(np.percentile(z[:,0],[0,50,100]),4),'channel %',np.round([min(z[:,1]),max(z[:,1])],4))
 # exact reproduction of published test and upgraded certificate
 for ms in [4,6,9,12]:
  k=(ms-2)*1247**2*1000//1250**2
  Y=np.interp(ms,x,y);P=y[(x>=0)&(x<=20)].max()
  for c in (np.floor(rates['old100'][k]*1000)/1000,rates['new'][k]):
   R=c*(1+P)
   print(file,ms,c,'Y, bound, eps pp',np.round([100*Y,100*(R-1),100*max(0,R-1-Y)/(1+c)],5))
with open('pairs.csv','w',newline='') as h:
 w=csv.writer(h);w.writerow('file curve shift_ms phase_ms eps_pp min_channel_error_pct early_ms late_ms'.split());w.writerows(rows)
# Same algorithm at both frames, but non-monotone adaptive mask
def ratio(x):return (x[2] if x[3]>=x[4] else x[1])/x[0]
x=np.array([1.,1.23,1.26,1.1019,1.10195]);z=x.copy();z[3]=1.102
assert np.all(x>=1+.998*(z-1)) and min(x/z)>=.998 and max(x/z)<=1 and ratio(x)<.998*ratio(z)
print('Adaptive:',min(x/z),ratio(x),.998*ratio(z))


# Necessary log drift between the early and late operators at the same late input.
for f in ['before','fig93_0']:
 x,y=np.loadtxt(f+'.csv',delimiter=',',skiprows=1).T[:2]
 a=(x>=0)&(x<=20)
 p=x[a][y[a].argmax()]
 c=rates['new'][10000*1247**2//1250**2]
 v=np.interp(12,x,y);P=max(y[a])
 assert p>=14
 gap=np.log(c*(1+P)/(1+v))
 print(f,'peak ms, log-gap, drift %, channel %, gap if Tmax denominator',p,gap,100*np.expm1(gap),100*np.tanh(gap/4),np.log(c*(1-v)/(1-P)))

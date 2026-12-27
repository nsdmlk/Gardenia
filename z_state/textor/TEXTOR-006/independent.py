"""Independent lower certificate. No calls to the previous certifiers."""
import numpy as np, csv
I=10**36
def exp_pos(x):
 # x/I >=0. Bound exp by positive terms and majorise the tail geometrically.
 assert 0<=x<=55*I
 a=b=lo=hi=I
 for j in range(1,231):
  a=a*x//(j*I)
  b=(b*x+j*I-1)//(j*I)
  lo+=a;hi+=b
 # after 230 all ratios < 1/4
 return lo,hi+(b+2)//3
K=10**9
def interval(i,N):
 a,b=exp_pos(i*I//N)
 L=exp_pos(a)[0];U=exp_pos(b)[1]
 return K-(K*I+L-1)//L,K-(K*I//U)
N=512
nodes=[interval(i,N) for i in range(4*N+1)]
floor=np.array([x for x,y in nodes],dtype=np.int64)
ceil=np.array([y+(K+8*N*N-1)//(8*N*N) for x,y in nodes]).astype(np.int64)
assert ceil[-1]>=K
ii=np.arange(4*N+1,dtype=np.int64)
def rho(c):
 i,r=np.divmod(ii*c,K)
 # lower chord for numerator at each knot; denominator interpolation error ≤ h²/8
 lo=((K-r)*floor[i]+r*floor[i+1])//K
 return int(min((lo*K)//ceil))
# H_j <= min(1,C*r**j), C=4/3.14159, r=1/(1+.001+.001^2/2)
num=2000000; den=2002001
p=400000;q=314159
j=0
while p>=q:
 p*=num;q*=den;j+=1
H=(p*K+q-1)//q
assert H<K
end=12*1000*1247**2//1250**2
c=[0]*(end+1);R=[0]*(end+1);g=0
for k in range(end+1):
 if k>=j:
  c[k]=((K-H)*R[k-j]+H*g)//K
  g=((den-num)*R[k-j]+num*g)//den
 R[k]=rho(c[k])
 assert c[k]<K and (k==0 or (c[k]>=c[k-1] and R[k]>=R[k-1]))
print('Knot count, first lag, H',len(c),j,H)
old={}
for name in ['wider','conservative']:
 v=np.loadtxt(name+'.csv',delimiter=',',skiprows=1)
 assert len(v)==len(c) and np.max(abs(v[:,0]-np.arange(end+1)*1250**2/(1247**2*1000)))<1e-12
 old[name]=np.rint(v[:,1]*10**8).astype('int64')*10
 diff=np.array(c)-old[name]
 print(name,'points below, smallest difference, strictly better:',sum(diff<0),min(diff)/K,sum(diff>0))
with open('envelope.csv','w',newline='') as s:
 w=csv.writer(s);w.writerow(['k','time_ms','old100','old115','new','rho'])
 for k in range(end+1):
  w.writerow([k,k*1250**2/(1247**2*1000),old['wider'][k]/K,old['conservative'][k]/K,c[k]/K,R[k]/K])
for t in range(1,13):
 k=t*1000*1247**2//1250**2
 print(t,k,old['wider'][k]/K,old['conservative'][k]/K,c[k]/K)


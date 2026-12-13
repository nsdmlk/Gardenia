import numpy as np,json,csv
from pathlib import Path
import matplotlib.pyplot as plt
src=Path('../GDN-C01-019')
P=json.loads((src/'locked.json').read_text())
t,r,b=np.loadtxt('../GDN-C01-020/inputs.csv',delimiter=',',skiprows=1).T
T,W,old=np.loadtxt(src/'56171.csv',delimiter=',',skiprows=1).T
z,r0=P['z'],P['r0']
u=r*r
rows=[];S=[]
# y = rho_tor^2, psi_N proportional to integral J(y)/y dy
def profile(tag,qa,n,s):
 a=qa*u/2
 m=(1-s/2)*qa/2*(1-u)/(1-a)
 assert min(m)>1 and max(a)<1
 H=sum(1/i for i in range(1,n+1))
 inner=a*(1+s/2*(H-1))
 def J(y):return 1-(1-a)*((1-y)/(1-u))**m
 # integrate deficit by change of variable v=((1-y)/(1-u))^m
 g,w=np.polynomial.legendre.leggauss(96)
 v=((1+g[:,None])/2)**(1/m)
 total=inner-np.log(u)-(1-a)*(1-u)/m*np.sum(w[:,None]*v/(1-(1-u)*v),axis=0)/2
 y=np.exp(-.05*total)
 for _ in range(6):
  yy=y+(1-y)*(1+g[:,None])/2
  err=(1-y)*np.sum(w[:,None]*J(yy)/yy,axis=0)/2-.05*total
  y=y+err*y/J(y)
 assert max(abs(err))<1e-10
 q95=qa*y/J(y)
 rows.append([tag,2/(1+s/2*(n-1)),min(q95),max(q95),min(m),max(m)])
 S.append(np.full_like(t,s))
for qa in [7.6,7.8,7.95]:
 for n in [2,3,4]:
  for s in [.6,.8,1.,1.2,1.4,1.6,1.8]:
   profile(f'{qa}/{n}/{s}',qa,n,s)
for n in [3,5,8,12,16,24]:
 k=np.arange(1,n+1)
 from scipy.optimize import brentq
 y=brentq(lambda y:sum((1-y)**k/k)-.05*sum(1/k),0,1)
 a=1-(1-u)**n
 qa=2*a/u
 q95=qa*y/(1-(1-y)**n)
 rows.append([f'smooth{n}',np.mean(qa)/n,min(q95),max(q95),0,0])
 S.append(2-2*u*n*(1-u)**(n-1)/a)
S=np.array(S)
c=P['C']*b*np.sqrt(r)/S*u/(1-u)/P['norm']
def solve(N):
 y=np.full(len(S),W[0]);out=[y]
 h=.001/N
 for i in range(len(t)-1):
  def rhs(x,v):
   R=r[i]+v*(r[i+1]-r[i]);C=c[:,i]+v*(c[:,i+1]-c[:,i])
   a=x/(250*R)
   G=a/(a*a+.0001)+a/(a*a+.0112)-.000225/a**3
   return 250*R*(z-(z+1.4)*a/np.sqrt(a*a+((z+1.4)/5)**2)+C*G)/(P['tau']*(R/r0)**2)
  for j in range(N):
   k=rhs(y,j/N);l=rhs(y+h*k/2,(j+.5)/N);p=rhs(y+h*l/2,(j+.5)/N)
   y=y+h*(k+2*l+2*p+rhs(y+h*p,(j+1)/N))/6
   assert min(y)>1
  out.append(y)
 return np.array(out)[np.rint((T-t[0])*1000).astype(int)]
Y=solve(8)
print('step',abs(Y-solve(4)).max())
E=Y[1:]-W[1:,None]
with open('scores.csv','w',newline='') as fp:
 wr=csv.writer(fp);wr.writerow('profile,q0_mean,q95_min,q95_max,m_min,m_max,s_mean,RMSE,bias,final,centered_RMSE,relative_RMS'.split(','))
 for i,row in enumerate(rows):
  e=E[:,i];v=row+[S[i].mean(),np.mean(e**2)**.5,e.mean(),Y[-1,i],e.std(),np.mean((e/W[1:])**2)**.5]
  wr.writerow(v)
  if i in range(28,35) or i>=63:print(row[0],np.round(v[1:],3))
np.savetxt('predictions.csv',np.c_[T,W,Y],delimiter=',',header='t_s,W_mm,'+','.join(a[0] for a in rows),comments='')
print('late',W[-1]-W[11],Y[-1,28:35]-Y[11,28:35])
fig,axes=plt.subplots(1,3,figsize=(13,4),layout='constrained')
x=np.linspace(.001,1,2000);h=x*x
for i in [29,30,31,33]:
 s=S[i,0];a=7.8*u[0]/2;v=h/u[0];m=rows[i][5]
 j=np.where(v<=1,a/u[0]*(1-s/2+s/2*3*(1-v)**2),a/u[0]*(1-s/2)*np.minimum(1,(1-h)/(1-u[0]))**(m-1))
 I=np.where(v<=1,a*((1-s/2)*v+s/2*(1-(1-v)**3)),1-(1-a)*np.minimum(1,(1-h)/(1-u[0]))**m)
 axes[0].plot(x,7.8*h/I,label=f's={s:g}')
 axes[1].plot(x,j)
 axes[2].plot(T,Y[:,i])
axes[2].scatter(T,W,color='black',s=9,label='TCV 56171',zorder=4)
for ax in axes[:2]:ax.axvline(r[0],ls=':',color='gray');ax.set_xlabel('rho (toroidal)')
axes[0].set_ylabel('q at t0');axes[1].set_ylabel('dJ/d(rho²) at t0');axes[2].set(xlabel='t, s',ylabel='W, mm')
axes[0].legend();axes[2].legend()
fig.savefig('profiles.png',dpi=150)
print('range',min(a[2] for a in rows[:63]),max(a[3] for a in rows[:63]))
print(rows[50],rows[51])
print('baseline',np.std(np.loadtxt('../GDN-C01-020/results.csv',delimiter=',',skiprows=1)[1:,6]-W[1:]))

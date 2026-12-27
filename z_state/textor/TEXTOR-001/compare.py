import numpy as np, matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid as integ
def read(n):return np.loadtxt(str(n)+'.csv',delimiter=',',skiprows=1).T[:2]
D=.1247**2/(np.pi**2*.001)
t,y=read('peak'); u,w=read('width')
print(D,np.percentile(w[(u>=-10)&(u<=0)],[0,50,100]))
for a,b in [(-10,0),(10,75)]:
 print(np.percentile(y[(t>=a)&(t<=b)],[10,50,90]))
print(np.interp([0,1,2,2.5,3,5,10],t,y))
fig,axes=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
ax=axes[0];ax.plot(t,y*100,color='#192d46',label='TEXTOR · линия рис. 2')
time=np.linspace(0,10,501)
pred=[]
for W in [50,60,70,120]:
 tau=(W/124.7)**2
 a=np.exp(-time/tau)
 upper=4/np.pi*sum((-1)**j*np.exp(-time*(2*j+1)**2/tau)/(2*j+1) for j in range(120))
 upper[0]=1.
 print(W,tau,tau*np.log(20),a[50],upper[50])
 pred.extend(zip([W]*len(a),time,a,upper))
 if W==60:ax.plot(time,14*a,color='#cb5227',label='Gardenia · 60 мм, 1-я мода')
 if W==70:ax.plot(time[1:],14*upper[1:],'--',color='#098375',label='Верхняя оценка · 70 мм')
ax.set(xlim=(-5,10),ylim=(0,16),xlabel='Время от отключения, мс',ylabel='Превышение температуры, %',title='А   Спад после отключения ECRH')
ax.axvline(0,color='grey',lw=.8);ax.legend(fontsize=8,loc='upper right')
np.savetxt('decay.csv',pred,delimiter=',',header='W_mm,ms,first_mode,uniform_upper_series',comments='')
ax=axes[1];rows=[]
for P,W,color in [(400,.05,'#cb5227'),(300,.06,'#126b96'),(200,.07,'#098375')]:
 z,h=read(P);x=np.sqrt(z)
 r=np.linspace(0,1,2001)
 # source evaluated on published temperature. No adjustment of q or D.
 f=np.exp(-(r*W/2/.01904)**2)*(-np.expm1(-np.exp(8*np.interp(r,np.r_[x,1],np.r_[h,0]))))
 g=integ(integ(f,r,initial=0),r,initial=0)
 shape=1-g/g[-1]
 test=np.arange(.2,.81,.1)
 obs=np.interp(test,z,h)/h[0]
 calc=np.interp(np.sqrt(test),r,shape)/np.interp(x[0],r,shape)
 print(P,h[0],np.round(obs,3),np.round(calc,3),np.sqrt(np.mean((obs-calc)**2)),np.sqrt(np.mean((obs-(1-test)/(1-z[0]))**2)))
 rows.extend(zip([P]*7,test,obs,calc,(1-test)/(1-z[0])))
 ax.plot(test*2-1,obs,'o',color=color,label=str(P)+' кВт')
 ax.plot(2*r*r-1,shape/np.interp(x[0],r,shape),color=color)
ax.plot([-1,1],[1/(1-z[0]),0],':',color='grey',label='Равномерный источник')
ax.set(xlabel='Координата поверхности Ω',ylabel='Доля превышения у центра',title='Б   Профили TEXTOR и расчётные линии')
ax.legend(fontsize=8)
for ax in axes:ax.grid(alpha=.17);ax.spines[['right','top']].set_visible(False)
fig.savefig('comparison.png',dpi=180)
np.savetxt('shapes.csv',rows,delimiter=',',header='kW,z,observed_norm,model_balance_norm,uniform',comments='')
# Sensitivity, fixed windows, no optimization
for dt in [1,2,3,5]:
 tau=(60/124.7)**2
 print('boxcar ms, percent at 3ms',dt,14*(max(dt-3,0)+tau*(np.exp(-max(3-dt,0)/tau)-np.exp(-3/tau)))/dt)
from itertools import product
stress=[]
for P,W,base in [(400,.05,93),(300,.06,171),(200,.07,229)]:
 z,h=read(P);x=np.sqrt(z)
 for db,dc,di in product((-1,0,1),repeat=3):
  hh=h*(582-base)+db
  hh[0]+=dc
  hh[1:]+=di
  hh/=582-base-db
  f=np.exp(-(r*W/2/.01904)**2)*(-np.expm1(-np.exp(8*np.interp(r,np.r_[x,1],np.r_[hh,0]))))
  g=integ(integ(f,r,initial=0),r,initial=0)
  shape=1-g/g[-1]
  obs=np.interp(test,z,hh)/hh[0]
  calc=np.interp(np.sqrt(test),r,shape)/np.interp(x[0],r,shape)
  stress.append([P,db,dc,di,np.sqrt(np.mean((obs-calc)**2)),np.sqrt(np.mean((obs-(1-test)/(1-z[0]))**2))])
 a=np.array(stress[-27:])
 print(P,a[13,4:],a[:,4].min(),a[:,4].max(),sum(a[:,4]<a[:,5]))
np.savetxt('stress.csv',stress,delimiter=',',header='kW,baseline_px,central_px,interior_px,rmse,uniform_rmse',comments='')



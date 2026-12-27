import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad,cumulative_trapezoid as integ
import matplotlib.pyplot as plt
def read(f):return np.loadtxt(str(f)+'.csv',delimiter=',',skiprows=1).T[:2]
def curve(f,t):return np.interp(t,*read(f))
def sample(f,a,b):return curve(f,np.arange(a,b+.1,2))
def stat(x):return np.round(np.percentile(x,[10,50,90]),3)
pre=100*sample('before',-46,-4)
B=np.median(pre)
Y0=100*curve('peak',0)
print('pre',stat(pre),np.std(pre))
for a,b in [(4,20),(10,74),(34,74),(56,74)]:
 y=100*sample('peak',a,b)
 print(a,b,stat(y),'Wmm',stat(1000*sample('width',a,b)),'err',np.sqrt(np.mean(y*y)),np.sqrt(np.mean((y-B)**2)))
print('preW',stat(1000*sample('width_on',-46,-4)))
for f,a,b in [('before',-46,-4),('peak',10,74)]:
 print('phase', [np.median(100*sample(f,a+i,b+i)).round(2) for i in [-1,0,1]])
T=2
def response(t,W):
 tau=(W/124.7)**2
 inst=np.exp(-np.maximum(t,0)/tau)
 def area(z):return np.minimum(z,0)+tau*(-np.expm1(-np.maximum(z,0)/tau))
 return np.array([inst,(area(t)-area(t-T))/T,(area(t+1)-area(t-1))/T,(area(t+2)-area(t))/T])
ts=np.arange(0,11,1)
pred=B+(Y0-B)*response(ts,60)
print('t,y,pred',np.round(np.array([ts,100*curve('peak',ts),*pred]).T[:6],3))
np.savetxt('windows.csv',np.array([ts,100*curve('peak',ts),*pred]).T,delimiter=',',header='ms,line_pct,instant,end,center,start',comments='')
for N in (4,8,16,32,100,400):
 m=quad(lambda z:1-ndtr(z)**N-ndtr(-z)**N,0,12)[0]
 print('range',N, np.round(2*m*1.8*np.array([1,.5,.5*np.sqrt(30/128)]),3))
fig,ax=plt.subplots(1,3,figsize=(14,4.3),layout='constrained')
for a,f,lim,title in zip(ax,['before','peak','peak'],[(-48,0),(-3,10),(0,75)],['До включения','Первые миллисекунды','После выключения']):
 t,v=read(f);a.plot(t,100*v,color='#162d46',label='Линия TEXTOR')
 a.axhline(B,color='#138673',ls='--',label='Медиана до нагрева')
 a.set(xlim=lim,ylim=(0,16 if a==ax[1] else 9),title=title,xlabel='Время от переключения, мс')
 a.grid(alpha=.2);a.spines[['right','top']].set_visible(False)
ax[0].set_ylabel('Превышение температуры, %')
ax[0].legend(fontsize=8,loc='lower left')
t=np.linspace(0,10,501)
r=B+(Y0-B)*response(t,60)
ax[1].fill_between(t,r[3],r[1],color='#e8a348',alpha=.42,label='Окно 2 мс + фон до нагрева')
ax[1].plot(t,Y0*response(t,60)[0],color='#d54c34',label='Без обработки')
ax[1].legend(fontsize=8,loc='upper right')
ax[2].set_ylim(0,16)
fig.savefig('diagnostic.png',dpi=160)
# Independent spatial input, not used in any time prediction
rows=[]
for P,W in [(400,50),(300,60),(200,70)]:
 z,h=read(P);x=np.sqrt(z);r=np.linspace(0,1,2001)
 for d in [19.04,15/(2*np.sqrt(np.log(2)))]:
  f=np.exp(-(r*W/2/d)**2)*(-np.expm1(-np.exp(8*np.interp(r,np.r_[x,1],np.r_[h,0]))))
  g=integ(integ(f,r,initial=0),r,initial=0)
  shape=1-g/g[-1];test=np.arange(.2,.81,.1)
  obs=np.interp(test,z,h)/h[0]
  calc=np.interp(np.sqrt(test),r,shape)/np.interp(x[0],r,shape)
  rows.append([P,W,d,100*np.sqrt(np.mean((obs-calc)**2)),100*np.mean(calc-obs)])
print(np.round(rows,3))
np.savetxt('beam.csv',rows,delimiter=',',header='kW,W_mm,d_mm,rmse_pp,bias_pp',comments='')
# Two O-point passes in a rotation, 1 ms apart. All possible earlier phases,
# for a timestamp at the end of a frame. Bound the excess using the uniform slab.
out=[]
for W in [50,60,70]:
 tau=(W/124.7)**2
 for t in [1,2,2.5,3,4]:
  phase=np.linspace(0,1,1001)
  tt=t-2+phase
  upper=lambda x:np.minimum(1.,4/np.pi*np.exp(-np.maximum(x,0)/tau))
  bound=B+(Y0-B)*.5*(upper(tt)+upper(tt+1))
  out.append((W,t,100*curve('peak',t),max(bound)))
print(np.round(out[-5:],3))
np.savetxt('passes.csv',out,delimiter=',',header='W_mm,ms,display_pct,two_pass_upper_pct',comments='')

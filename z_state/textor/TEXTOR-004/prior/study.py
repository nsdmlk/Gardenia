import numpy as np, csv
from PIL import Image
from scipy.special import ndtr
from scipy.integrate import quad
import matplotlib.pyplot as plt
def write(f,cols,rows):
 with open(f+'.csv','w',newline='') as stream:
  c=csv.writer(stream);c.writerow(cols.split());c.writerows(rows)
def load(f):return np.loadtxt(f+'.csv',delimiter=',',skiprows=1).T[:2]
def at(data,t):return np.interp(t,*data)
def grid(a,b):return np.arange(a,b+.01,2)
ep=[load(f) for f in ['before','peak','width_on','width']]
from pathlib import Path
if not Path('fig.png').exists():
 th=[load('fig93_'+str(i)) for i in range(4)]
else:
 r,g,b=np.array(Image.open('fig.png').convert('RGB')).transpose(2,0,1)
 th=[]
 for x1,x2,y1,y2,x0,scale,base,den in [(93,581,11,194,213,2.47,194,610),(619,862,10,193,663,2.53,193,610),(93,581,206,386,213,2.47,500,2260),(622,862,207,387,666,2.48,500,2260)]:
  mask=(r>165)&(g<110)&(b<110)
  pts=[]
  for x in range(x1,x2):
   yy=np.where(mask[y1:y2,x])[0]+y1
   if len(yy):pts.append(((x-x0)/scale,(base-np.median(yy))/den))
  th.append(np.array(pts).T)
 for i,v in enumerate(th):write('fig93_'+str(i),'ms value',v.T)
windows=[(-46,-4),(4,20),(10,30),(34,74),(56,74)]
stats=[];times=[]
for label,(on,off,won,woff) in [('EPS',ep),('thesis',th)]:
 def med(a,l,h):return np.median(at(a,grid(l,h)))
 B=med(on,-46,-4); W=med(won,-46,-4)
 for l,h in windows:
  t=grid(l,h);u=at(on if l<0 else off,t);w=at(won if l<0 else woff,t);p=B*(w/W)**2
  rms=lambda a:np.sqrt(np.mean(a*a))*100
  stats.append([label,l,h,1000*np.median(w),100*np.median(u),100*np.median(p),np.median(u/p),rms(u-p),rms(u-B)])
  print(label,l,np.round(stats[-1][3:],3))
 for kind,data in [('rise',on),('fall',off)]:
  t=np.arange(0,24,.005);y=at(data,t)
  for bg,c in [('pre',B),('late',med(off,10,74)),('zero',0)]:
   if kind=='rise' and bg!='pre':continue
   for top,a in ([('max20',max(y[t<=20])),('at10',at(on,10))] if kind=='rise' else [('at0',at(off,0)),('preceding',med(off,-10,-2))]):
    z=(y-c)/(a-c)
    if kind=='fall':z=1-z
    def cross(p):
     k=np.where(z>=p)[0];return t[k[0]] if k.size else float('nan')
    ts=[cross(x) for x in [.1,.5,.9,.95]]
    times.append([label,kind,bg,top,c,a,*ts,ts[2]-ts[0]])
    if bg=='pre' or (top=='at0' and bg=='late'): print(label,kind,bg,top,np.round(times[-1][5:],3))
write('ohmic','source first_ms last_ms W_mm median_pct predicted_pct required_factor rms_W2_pp rms_flat_pp',stats)
write('times','source edge baseline reference B Y t10 t50 t90 t95 duration_10_90',times)
rng=np.random.default_rng(99183)
noise=[]
for n in [4,8,16,32,64,100,200,400]:
 lo=[];hi=[]
 for i in range(20):
  a=rng.standard_normal((2000,n));lo.extend(a.min(axis=1));hi.extend(a.max(axis=1))
 for tag,s in [('single',.018),('four',.009),('projection',.009*np.sqrt(30/128))]:
  v=100*((1+s*np.array(hi))/(1+s*np.array(lo))-1)
  noise.append([tag,n,s,*np.percentile(v,[10,50,90]),v.std(),(v>=5).mean()])
  if n in [8,100,400]:print(tag,n,np.round(noise[-1][3:],3))
write('noise','case N sigma p10 median p90 std_pp prob_ge5',noise)
# Normalized response to a constant beam. Homogeneous Dirichlet heat equation.
def lin(t,W,d,K=128):
 a=np.arange(1,2*K,2)
 x,wt=np.polynomial.legendre.leggauss(512)
 u=(np.cos(np.outer(a*np.pi/2,x))@(wt*np.exp(-(W*x/(2*d))**2)))/a**2
 return 1-np.exp(-np.outer(np.maximum(t,0)/(W/124.7)**2,a*a))@u/u.sum()
F0=1-np.exp(-1)
bound=[]
for d in [19.04,15/(2*np.sqrt(np.log(2)))]:
 for W in [115,120,125]:
  t=np.linspace(0,12,1201)
  y=F0*lin(t,W,d)
  assert max(abs(y-F0*lin(t,W,d,64)))<.0001
  for h in [3,4,5,6]:
   k=h*100
   bound.append([W,d,h,y[k],np.trapezoid(y[k-200:k+1],dx=.01)/2,y[k-200]])
write('rise_bounds','W_mm d_mm t_ms min_instant min_boxcar min_any_2ms',bound)
print('bounds',np.round(bound[8:12],4))
# Time required for a first-order step followed by a 2 ms trailing average
t=np.linspace(0,12,12001)
for W in [60,70,120,125]:
 tau=(W/124.7)**2
 A=lambda x:np.minimum(x,0)+tau*(-np.expm1(-np.maximum(x,0)/tau))
 v=1-(A(t)-A(t-2))/2
 ts=np.interp([.1,.5,.9],v,t)
 print('step',W,tau,np.log(9)*tau,ts,ts[-1]-ts[0])
fig,axes=plt.subplots(2,2,figsize=(12,7.5),layout='constrained')
blue='#193c54';red='#c45229';green='#00816e'
on,off,won,woff=ep
B=med(on,-46,-4); W=med(won,-46,-4)
a=axes[0,0];t=grid(4,74)
a.plot(t,at(off,t)*100,'o-',ms=3,color=blue,label='Линия EPS')
a.plot(t,B*(at(woff,t)/W)**2*100,color=red,label='Только масштаб W²')
a.axhline(100*B,color=green,ls='--',label='До включения')
a.set(title='A   Проверка омического фона',xlabel='После отключения, мс',ylabel='Температурный пик, %',ylim=(0,8))
a=axes[0,1]
for tag,name,col in [('single','Один профиль',red),('four','Четыре ветви',blue),('projection','С проекцией 30/128',green)]:
 vals=np.array([r[1:] for r in noise if r[0]==tag])
 a.plot(vals[:,0],vals[:,3],'.-',color=col,label=name)
 a.fill_between(vals[:,0],vals[:,2],vals[:,4],alpha=.1,color=col)
a.axhline(100*B,color='gray',ls='--');a.set(xscale='log',title='Б   Синтетический сигнал без нагрева',xlabel='Число независимых точек',ylabel='Медиана размаха / минимум, %')
a=axes[1,0];t=np.linspace(0,12,1201)
norm=lambda data,s:(at(data,t)-B)/(s-B)
obs=norm(on,max(at(on,t*20/12)))
print('obs',obs[[300,400,500,600]])
a.plot(t,obs,color=blue,label='Рост EPS / пик первых 20 мс')
a.plot(t,F0*lin(t-2,125,19.04),color=red,label='Нижняя оценка с задержкой 2 мс')
a.set(title='В   Ступенчатое включение',xlabel='После включения, мс',ylabel='Доля прироста')
a=axes[1,1];tau=(60/124.7)**2
a.plot(t,norm(off,at(off,0)),color=blue,label='Спад EPS над исходным фоном')
a.plot(t,np.exp(-t/tau),color=red,label='Первая мода, 60 мм')
a.plot(t,(A(t)-A(t-2))/2,color=green,label='Среднее за предыдущие 2 мс')
a.set(title='Г   Отключение',xlabel='После отключения, мс',ylabel='Оставшаяся доля')
for a in axes.flat:
 a.legend(fontsize=8,frameon=False);a.grid(alpha=.17);a.spines[['top','right']].set_visible(False)
fig.savefig('overview.png',dpi=160);fig.savefig('overview.pdf')
# Temporal sampling and threshold sensitivity
phases=[]
for label,(on,off,won,woff) in [('EPS',ep),('thesis',th)]:
 B=med(on,-46,-4)
 for kind,data in [('rise',on),('fall',off)]:
  for ph in np.arange(0,2,.05):
   t=np.arange(-6,24,2)+ph
   vals=at(data,t)
   a=max(at(data,np.arange(0,20,.01))) if kind=='rise' else at(data,0)
   z=(vals-B)/(a-B)
   if kind=='fall':z=1-z
   def first(v):
    ix=np.where((z[1:]>=v)&(z[:-1]<v)&(t[1:]>=0))[0]
    if not len(ix):return np.nan
    k=ix[0];return t[k]+2*(v-z[k])/(z[k+1]-z[k])
   phases.append([label,kind,ph,first(.1),first(.9),first(.9)-first(.1)])
  v=np.array([a[-1] for a in phases[-40:]])
  print('phase',label,kind,np.nanmin(v),np.nanmax(v),sum(np.isnan(v)))
write('phases','source edge phase t10 t90 duration',phases)


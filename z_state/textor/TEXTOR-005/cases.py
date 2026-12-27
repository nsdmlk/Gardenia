import numpy as np,csv
from matplotlib import pyplot as plt
def load(f):return np.loadtxt(f+'.csv',delimiter=',',skiprows=1).T[:2]
def save(f,col,arr):
 with open(f+'.csv','w',newline='') as h:
  w=csv.writer(h);w.writerow(col.split());w.writerows(arr)
grid,c=load('wider')
def rate(a):
 # Round down the bound to 0.001.
 return np.floor(c[np.searchsorted(grid,np.maximum(a-2,0),side='right')-1]*1000+1e-9)/1000
t0=np.round(np.arange(2,14.001,.01),2)
r=rate(t0)
fig,aa=plt.subplots(2,2,figsize=(12,7.6),layout='constrained')
blue='#163853';green='#077f79';red='#bc4829'
out=[];scan=[]
for ax,f,title in [(aa[0,0],'before','А   TEXTOR · EPS 2006'),(aa[0,1],'fig93_0','Б   TEXTOR · диссертация 2007')]:
 t,y=load(f)
 B=np.median(np.interp(np.arange(-46,-3,2),t,y));P=y[(t>=0)&(t<=20)].max()
 peak_t=t[(t>=0)&(t<=20)][np.argmax(y[(t>=0)&(t<=20)])]
 for shift in [-2,-1,0,.5,1,1.5,2]:
  for tag,u in [('any',1.),('edge',0.),('background',B/(1+B))]:
   valid=t0+2+shift<peak_t
   delta=r*P-(1-r)*u-np.interp(t0+shift,t,y)
   k=np.argmax(np.where(valid,delta,-100))
   scan.append([f,tag,shift,t0[k],delta[k],max(0,np.max((delta/(1+r))[valid]))])
   if tag=='any':print(f,tag,shift,np.round(scan[-1][3:],5))
   for h in (4,5,6,7,8,9,10,11,12,13,14):
    if h+2+shift>peak_t:continue
    Y=np.interp(h+shift,t,y)
    ch=rate(float(h));fixed=ch*P-(1-ch)*u
    out.append([f,tag,h,shift,B,P,Y,ch,fixed,fixed-Y,max(0,(fixed-Y)/(1+ch))])
    if shift==0 and tag=='any': print(h,np.round(out[-1][6:],6))
 ax.plot(t0,100*np.interp(t0,t,y),color=blue,lw=2,label='Линия из публикации')
 ax.plot(t0,100*(np.maximum(0,r*P-(1-r)*B/(1+B))),color=green,ls='--',label='При минимуме ≤ 1+B')
 ax.plot(t0,100*np.maximum(0,r*(1+P)-1),color=red,label='Без вычитания фона')
 ax.set(xlim=(2,14),ylim=(0,27),xlabel='От включения, мс',ylabel='Пик, %',title=title)
save('sensitivity','trace case time_ms shift_ms B P Y c minimum margin eps_fixed_B',out)
save('scan','trace case shift_ms largest_at_ms max_gap max_min_error',scan)
t,a,b,k=np.loadtxt('two_channels.csv',delimiter=',',skiprows=1).T
ax=aa[1,0]
ax.plot(t,100*a,label='Центр, задержка 2 мс',color=blue)
ax.plot(t,100*b,label='Точка W/8 без задержки',color=green)
ax.set(xlim=(0,10),xlabel='От включения, мс',ylabel='Превышение, %',title='В   Контрпример · те же уравнения')
ax=aa[1,1]
ax.plot(t,100*k,color=blue,label='Два внутренних канала')
ax.plot(t,100*a,color=green,label='Центр и граница')
ax.scatter([4],[100*k[40]],color=red,zorder=5)
ax.set(xlim=(0,10),xlabel='От включения, мс',ylabel='Контраст max/min − 1, %',title='Г   Выбор минимума меняет результат')
for ax in aa.flat:
 ax.legend(fontsize=8,frameon=False);ax.grid(alpha=.18);ax.spines[['top','right']].set_visible(False)
fig.savefig('fig.pdf');fig.savefig('fig.png',dpi=160)





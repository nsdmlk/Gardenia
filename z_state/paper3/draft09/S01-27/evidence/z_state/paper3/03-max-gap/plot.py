"""Make vector figures from the saved curves."""
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
def read(n):
    return np.genfromtxt(p/n,names=True,delimiter=',')
v=read('trajectories.csv')
u=read('profiles.csv')
fig,axs=plt.subplots(1,2,figsize=(10,3.8))
fig.subplots_adjust(left=.086,bottom=.18,right=.966,top=.88,wspace=.31)
cols=['#126686','#ba4a22','#00816e']
for ax in axs:
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',color='#d8e3e5',lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(labelsize=9)
a,b=axs
for j,(n,name) in enumerate([('cap','Один излом'),('mix','Смесь крайних форм'),('slope_mix','Смесь с пределом наклона')]):
    a.plot(u['x'],100*u[n],color=cols[j],lw=2.1,ls=['-','--',':'][j],label=name)
a.set(xlabel='Координата от центра до края',ylabel='Превышение температуры, %',xlim=(0,1),ylim=(0,5.35))
a.set_title('Одинаковые пик и среднее',loc='left',size=11,weight='bold')
a.legend(frameon=False,fontsize=8.5,loc='lower left')
for j,(s,name) in enumerate([('mix','Без предела наклона'),('slope_mix','С пределом наклона')]):
    b.plot(v['ms'],v['cap']-v[s],color=cols[j+1],ls=['-','--'][j],lw=2.3,label=name)
b.plot(v['ms'],v['cos']-v['smooth_mix'],color=cols[0],lw=2.1,ls=':',label='Гладкий пример')
b.set(xlabel='Время после включения, мс',ylabel='Разрыв ширин, нм',xlim=(0,5),ylim=(0,54))
b.set_title('Расхождение при одном пучке',loc='left',size=11,weight='bold')
b.legend(frameon=False,fontsize=8.6,loc='upper left')
fig.savefig(p/'comparison.pdf',metadata={'CreationDate':None})

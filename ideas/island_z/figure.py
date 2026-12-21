"""Regenerate the four-panel summary from the saved tables."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

D = Path(__file__).resolve().parent


def data(name):
    with (D/name).open() as f:
        return list(csv.DictReader(f))


def fmt(t, pos=None):
    return f'{t:g}'.replace('.', ',').replace('-', '−')


def range_plot(ax, records, key, value, grid, color):
    spread = np.array([np.percentile([float(r[value]) for r in records
                          if float(r[key]) == u], [0, 50, 100]) for u in grid])
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.fill_between(grid, spread[:,0], spread[:,2],color=color,alpha=.13)
    ax.plot(grid, spread[:,1],color=color,lw=2,marker='o',ms=5)
    ax.vlines(grid,spread[:,0],spread[:,2],colors=color,alpha=.6)
    ax.set_xticks(grid)
    ax.minorticks_off()
    ax.xaxis.set_major_formatter(FuncFormatter(fmt))
    ax.yaxis.set_major_formatter(FuncFormatter(fmt))
    ax.set_xlim(grid[0]/1.6,grid[-1]*1.6)


ink,blue,rust,teal='#142E43','#185DA6','#B74A15','#087369'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,
                     'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,
                     'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#B9C8D2','axes.titleweight':'bold'})
fig,axes=plt.subplots(2,2,figsize=(12.4,8.6))
fig.subplots_adjust(left=.085,right=.972,bottom=.134,top=.765,wspace=.25,hspace=.64)
fig.text(.055,.938,'Gardenia    /    Физика магнитного острова',fontsize=12,color=teal,weight='bold')
fig.text(.055,.878,'Как меняется время подавления острова?',fontsize=21,weight='bold')
fig.text(.055,.843,'Численный опыт с заданными профилями. В каждой паре совпадают начальная ширина, скорость и средний градиент.',fontsize=10.7)
for ax in axes.flat:
    ax.grid(axis='y',color='#DFE7EC',lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=3)
    ax.xaxis.set_major_formatter(FuncFormatter(fmt))
    ax.yaxis.set_major_formatter(FuncFormatter(fmt))
p=data('profile.csv')
k,b,n=np.array([(float(r['helical']),float(r['b']),int(r['n'])) for r in p]).T
ax=axes[0,0]
x=np.linspace(0,1,500)
h=b@np.cos(np.pi*np.outer(n,x))
ax.plot(x,.5+h,color=blue,lw=2,label='Профиль +')
ax.plot(x,.5-h,color=rust,lw=2,ls='--',label='Профиль −')
ax.axhline(.5,color=ink,lw=.7,alpha=.5)
ax.set(xlim=(0,1),ylim=(.15,.87),xlabel='Расстояние от центра / полуширина',ylabel='Локальная доля выравнивания')
ax.set_title('A     Разные внутренние профили',loc='left',pad=11,fontsize=12)
ax.legend(ncol=2,frameon=False,fontsize=9,loc='upper center')
ax=axes[0,1]
s=np.linspace(0,4,700)
q=(k*b)@np.exp(-np.outer(n**2,s))
ax.fill_between(s,0,1000*q,color=teal,alpha=.13)
ax.plot(s,1000*q,color=teal,lw=2)
ax.scatter([0],[0],s=22,color=ink,zorder=4,clip_on=False)
ax.text(.46,.64,'Площадь под кривой $Q$\n$Z_1 = 0{,}00311$',transform=ax.transAxes,color=teal,fontsize=11)
ax.set(xlim=(0,4),ylim=(0,3.8),xlabel='Безразмерное время диффузии $s$',ylabel='Вклад профиля +,  $10^3 Q$')
ax.set_title('B     Отклик после совпадения при старте',loc='left',pad=11,fontsize=12)
ax=axes[1,0]
range_plot(ax,data('sweep.csv'),'chi_m2_s','gap_us',[.001,.01,.1,.3,1.],blue)
ax.set(xlabel='Эффективная диффузивность $χ$, м²/с',ylabel='Разница времён, мкс')
ax.set_title('C     Только форма  ·  60 сценариев',loc='left',pad=11,fontsize=12)
ax.text(.96,.82,'10 ширин × 6 каналов',ha='right',transform=ax.transAxes,fontsize=9.5,color=blue)
ax=axes[1,1]
range_plot(ax,data('slow.csv'),'tau0_s','gap_ms',[.001,.01,.1,1.,5.],rust)
ax.set(xlabel='Время релаксации средней моды $τ_0$, с',ylabel='Разница времён, мс')
ax.set_title('D     Добавлена средняя мода  ·  6 каналов',loc='left',pad=11,fontsize=12)
ax.text(.04,.89,'145 мм, $χ=0{,}1$ м²/с',transform=ax.transAxes,fontsize=9.5,color=rust)
fig.text(.055,.046,'C и D показывают медиану и диапазон по сценариям. Пары профилей подобраны отдельно. В панели D единицы времени — миллисекунды.',fontsize=9.3)
fig.text(.055,.021,'Модельные параметры. Данных разрядов на графике нет.',fontsize=9.3,color=teal)
fig.savefig(D/'impact.png',dpi=165,facecolor='white')

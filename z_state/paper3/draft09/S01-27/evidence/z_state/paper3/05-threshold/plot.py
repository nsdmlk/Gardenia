import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
out=Path(__file__).resolve().parent
v=pd.read_csv(out/'paths.csv')
data=v[v.n==96]
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'text.color':'#14314e','axes.labelcolor':'#14314e','axes.titleweight':'bold'})
fig,axes=plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
for k,col,label in [('cold','#007a75','Пик 0,002%'),('hot','#c44c23','Пик 0,9%')]:
    a=data.query('kind=="step" and profile==@k')
    l=a[a.time_s<=.003]
    r=a[a.time_s<=48.]
    axes[0].plot(1e3*l.time_s,l.from_start_nm,lw=2.2,color=col,label=label)
    axes[1].plot(r.time_s,r.width_mm,lw=2.2,color=col,label=label)
    axes[1].scatter(r.iloc[-1].time_s,r.iloc[-1].width_mm,s=28,color=col)
axes[0].set_title('Изменение ширины, нм',loc='left')
axes[0].set_xlabel('Время, мс')
axes[0].legend(frameon=False,loc='lower right')
axes[1].set_title('Полная ширина, мм',loc='left')
axes[1].set_xlabel('Время, с')
axes[1].set_xlim(31,49)
axes[1].set_ylim(0,21)
axes[1].axhline(1,lw=.9,ls='--',color='#777777')
axes[1].text(32,1.8,'Порог остановки')
for ax in axes:ax.grid(axis='y',color='#cbd3d9',alpha=.45)
fig.savefig(out/'trajectory.pdf')

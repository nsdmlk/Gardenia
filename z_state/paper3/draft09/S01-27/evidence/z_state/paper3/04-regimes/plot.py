import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from pathlib import Path
import pandas as pd,numpy as np
from scan import out,ref
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'text.color':'#14314e','axes.labelcolor':'#14314e','axes.titleweight':'bold'})
x=pd.read_csv(out/'scan.csv')
cmap=LinearSegmentedColormap.from_list('m',['#f1f5f7','#cae7dd','#71bfb0','#057878','#114465'])
fig,axes=plt.subplots(1,2,figsize=(10,5.2),layout='constrained',sharey=True)
for ax,p in zip(axes,[.25,1.]):
    g=x.query('ms==5 and offset_mm==0 and power==@p')
    def mat(col):return g.pivot(index='chi',columns='W_mm',values=col)
    h=mat('width_pct')
    m=ax.imshow(h,aspect='auto',origin='lower',cmap=cmap,vmin=0,vmax=10)
    ax.set_xticks(range(7),['50','60','80','100','124,7','140','160'])
    ax.set_yticks(range(8),['0,1','0,2','0,3','0,5','1','1,576','2','3'])
    ax.set_title('Мощность '+('0,25' if p<1 else '1,00')+' от опорной',loc='left',pad=10)
    ax.set_xlabel('Начальная ширина, мм')
    for (i,j),v in np.ndenumerate(h.to_numpy()):
        heat=mat('max_theta_pct').iloc[i,j]
        color='white' if v>5.85 else '#14314e'
        label=f'{v:.1f}'.replace('.',',')
        ax.text(j,i,label,ha='center',va='center',color=color,fontsize=10)
        if heat>10:ax.scatter(j+.32,i+.32,s=11,c='#e57c31',marker='o')
        elif v>5 and mat('width_nm').iloc[i,j]>=1000:
            ax.add_patch(Rectangle((j-.46,i-.46),.92,.92,facecolor='none',edgecolor='#ffcb59',linewidth=2))
axes[0].set_ylabel('Температуропроводность, м²/с')
fig.savefig(out/'map.pdf')
fig,axes=plt.subplots(1,2,figsize=(10,3.8),layout='constrained')
v=pd.read_csv(out/'validation.csv')
for ax,col,label in zip(axes,['nm','pct'],['Разрыв ширин, мкм','Ошибка прогноза эффекта, %']):
    for o,st,clr,sty in [(0,0,'#006d66','-'),(5,0,'#5b87aa','--'),(0,5,'#c55d20',':')]:
        u=v.query('W_mm==100 and cells==256 and offset_mm==@o and stiff==@st').pivot(index='ms',columns='profile',values='gain_nm')
        y=u.high-u.low
        y=y/1000 if col=='nm' else y*100/(u.high+u.low)
        ax.plot(y.index,y,sty,marker='o',ms=4,color=clr,lw=2,label=f'δ = {o} мм, S = {st}')
    ax.axhline(1 if col=='nm' else 5,ls='--',color='#827e77',lw=1)
    ax.set_title(label,loc='left')
    ax.set_xlabel('Время, мс')
    ax.grid(axis='y',color='#cbd3d9',alpha=.5)
axes[0].legend(frameon=False,fontsize=9)
fig.savefig(out/'stress.pdf')

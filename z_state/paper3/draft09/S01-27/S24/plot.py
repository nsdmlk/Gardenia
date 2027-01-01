import numpy as np, matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
x=np.loadtxt('path_0.05.csv',delimiter=',',skiprows=1);t=x[:,0]
a=t<=0
fig,axs=plt.subplots(2,2,figsize=(7.6,4.2),layout='constrained')
teal,red,blue='#00766c','#ae4824','#14394f'
for i,j,label in [(1,teal,'Минус'),(7,red,'Плюс')]:
 axs[0,0].plot(t[a],x[a,i],color=j,label=label,lw=1.4)
 axs[0,1].plot(t[a],x[a,i+2],color=j,lw=1.4)
axs[0,0].legend(ncol=2,fontsize=8,frameon=False,loc='upper right')
axs[0,0].set_ylim(-.005,.21)
axs[1,0].plot(t[a],(x[:,10]-x[:,4])[a],color=blue)
axs[1,1].plot(t[~a],(x[:,10]-x[:,4])[~a],color=blue)
for i,(ax,s) in enumerate(zip(axs.flat,['Падающая мощность p','Второй фильтр J','До включения, ΔW (нм)','После включения, ΔW (нм)'])):
 ax.set_title(s,loc='left',fontsize=10)
 ax.grid(alpha=.22)
 ax.set_xlabel('Время, мкс')
fig.savefig('preparation.pdf')

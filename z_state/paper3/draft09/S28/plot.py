"""Plot the full record, not just the small terminal difference."""
from test28 import Atest,np,write
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
# The same independent S24-A modal dynamics as Atest, captured at each us.
series={}
list(Atest('DOP853',1,96,series))
write('traces',[dict(t_us=i+1,**{k:v[i] for k,v in series.items()}) for i in range(1010)])
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8398a1','axes.labelcolor':'#17374b','axes.titleweight':'bold','text.color':'#17374b'})
fig,axes=plt.subplots(1,2,figsize=(9.4,3.22),layout='constrained',gridspec_kw={'width_ratios':[1.35,1]})
for ax in axes:
 ax.grid(axis='y',alpha=.18)
 ax.axhline(0,color='#415361',lw=.8)
for key,label,color in [('res','Только время','#006c69'),('ohm','Только ток','#b34724'),('both','Оба вклада','#43538b'),('mixed','Знаковый вес и время','#8f4b86')]:
 z=series[key]
 axes[0].plot(np.arange(1,1011),z,lw=1.7,label=label,color=color)
 axes[1].plot(np.arange(11),1000*z[-11:],lw=1.8,color=color)
for pos in [250,500,750,1000]:axes[0].axvline(pos,ls=':',color='#7c8c96',lw=.7)
axes[0].set(xlabel='От начала подготовки, мкс',ylabel='Разность ширин, нм',title='Четыре импульса',xticks=[0,250,500,750,1000])
axes[0].legend(fontsize=8,ncol=2,frameon=False,loc='lower right')
axes[0].set_ylim(-.52,.51)
axes[1].set(xlabel='От начала паузы, мкс',ylabel='Разность ширин, пм',title='Финальная пауза')
fig.savefig('preparation.pdf',metadata={'CreationDate':None})

"""Data figure from the Mendeley arrays and the logged periods."""
from check_data import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
print('versions',matplotlib.__version__,h5py.__version__,np.__version__)
ink='#17374b';sea='#00716a';gold='#ae4928'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b3c9c9','text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,'pdf.fonttype':42})
fig,(a,b)=plt.subplots(2,1,figsize=(7,3.65),gridspec_kw={'height_ratios':[1.7,1]},layout='constrained')
for ax in [a,b]:
 ax.grid(axis='y',color='#cdd9de',lw=.5)
 ax.set_axisbelow(True)
a.set_title('A     Мощность ECH и метки локализации ECCD по ECE',loc='left',weight='bold',fontsize=10)
ix=(t>4250)&(t<4410)
a.plot(t[ix],p[ix],color=sea,lw=1.4)
for v in t5[(t5>=4250)&(t5<4410)]:
 a.axvline(v,color=gold,lw=1.15,ls='--');a.plot(v,3,'v',ms=5,color=gold)
a.set(xlabel='Время по меткам файла, мс',ylabel='ECHPWR, МВт',ylim=(0,3.2),xlim=(4250,4410),xticks=range(4250,4411,20))
b.set_title('Б     Сдвиг при замене зарегистрированных фронтов сеткой 75 Гц',loc='left',weight='bold',fontsize=10)
j=np.arange(len(k));b.plot(j,j*1000/75-(t[k]-t[k[0]]),color=gold,lw=2)
b.set(xlabel='Число полных периодов от первого фронта',ylabel='Сдвиг, мс',xlim=(0,114),xticks=[0,20,40,60,80,100,114],ylim=(0,41))
b.annotate('38 мс',(114,38),xytext=(-40,-1),textcoords='offset points',color=gold,weight='bold')
fig.savefig('clock.pdf',metadata={'CreationDate':None,'ModDate':None})

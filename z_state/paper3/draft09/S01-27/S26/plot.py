import csv,numpy as np,matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as p
mpl.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#94a5ae','text.color':'#17374b','axes.labelcolor':'#17374b','axes.titleweight':'bold'})
a,b='#00716a','#b74d22'
def page():
 fig,ax=p.subplots(1,2,figsize=(9,3.05),layout='constrained')
 for x in ax:x.grid(axis='y',alpha=.2)
 return fig,ax
fig,ax=page()
for j,axis in enumerate(ax):
 for i,c,name in [(j,a,'Рис. 9-3'),(j+2,b,'Ширина')]:
  t,y=np.loadtxt('data/fig93_%d.csv'%i,delimiter=',',skiprows=1).T
  if i>=2:
   axis=axis.twinx()
   axis.spines['right'].set_visible(True)
  axis.plot(t,y*(100 if i<2 else 1000),color=c,lw=1.65)
  axis.tick_params(axis='y',colors=c)
  axis.set_ylim(*((0,28) if i<2 else (40,140)))
  if i<2 and j==0:axis.set_ylabel('Перегрев, %',color=c)
  if i>=2 and j==1:axis.set_ylabel('Полная ширина, мм',color=c)
 ax[j].axvline(0,ls=':',color='#47525b')
 ax[j].set_xlabel('Время от переключения, мс')
 ax[j].set_title(['Включение ECRH','Выключение ECRH'][j])
fig.savefig('textor.pdf',metadata={'CreationDate':None})
fig,ax=page()
rows=list(csv.DictReader(open('crossings.csv')))
for i,(key,title) in enumerate([('delta_us','Разность времён, мкс'),('b_nm','Предельный допуск, нм')]):
 for pair,c,label in [('B',a,'Подготовка B'),('S22',b,'Контраст S22')]:
  xx,yy=zip(*[(int(r['x_um']),float(r[key])) for r in rows if r['pair']==pair])
  ax[i].loglog(xx,yy,'o-',label=label,color=c)
 ax[i].set_xlabel('Начальное превышение U, мкм')
 ax[i].set_title(title)
 ax[i].set_ylim(1,9000)
ax[0].axhline(1000,ls=':',color='#47525b');ax[0].text(4,1300,'1 мс')
ax[1].legend(loc='lower right',frameon=False,fontsize=9)
fig.savefig('times.pdf',metadata={'CreationDate':None})

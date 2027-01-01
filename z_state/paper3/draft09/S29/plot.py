import csv,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
with open('depth.csv') as f: rows=list(csv.DictReader(f))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':'#16374B','axes.edgecolor':'#91a5af','axes.titleweight':'bold','axes.labelcolor':'#16374b'})
fig,axes=plt.subplots(1,2,figsize=(9.1,3.45),layout='constrained')
for ax,pair,title in zip(axes,['B','S22'],['Подготовка B','Контраст S22']):
 ax.grid(alpha=.18);ax.axhline(0,color='#315267',lw=.8)
 for m,c,l in [('R','#344d99','Время R'),('O','#ab4828','Ток O'),('RO','#00786d','Вместе RO')]:
  a=[r for r in rows if r['pair']==pair and r['model']==m and r['method']=='FV128']
  ax.plot([float(v['depth_um']) for v in a],[float(v['late_minus_local_ns'])/(1 if pair=='B' else 1000) for v in a],'-o',lw=1.8,ms=2.8,color=c,label=l)
 ax.set(xlabel='Снижение уровня от b, мкм',ylabel='Поздний разрыв минус местный, '+('нс' if pair=='B' else 'мкс'),title=title,xlim=(-.09,5.04))
axes[0].legend(frameon=False,fontsize=9,loc='upper right')
fig.savefig('transfer.pdf',metadata={'CreationDate':None})

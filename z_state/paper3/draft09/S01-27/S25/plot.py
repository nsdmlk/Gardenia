import matplotlib as m
m.use('Agg')
import matplotlib.pyplot as plt
import csv,numpy as np
m.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
data=list(csv.DictReader(open('results.csv')))[:72]
fig,(a,b)=plt.subplots(1,2,figsize=(8,3.35),layout='constrained')
for ax,key,ttl in [(a,'ramp','Общая доза, 50 мс'),(b,'rise','Подача до 1 мм')]:
 for tag,color,label in [('S22','#00756c','Пара S22'),('B','#ae4824','Подготовка S24-B')]:
  z=[r for r in data if r['name']==key and r['pair']==tag]
  x,y=np.array([[float(r['off_um']),1e6*float(r['diff_s'])] for r in z]).T
  ax.loglog(x,y,'o-',color=color,label=label)
 ax.grid(alpha=.23,which='major')
 ax.set_title(ttl,loc='left',weight='bold',color='#16354d')
 ax.set_xticks([3,30,100,500,2000],['3','30','100','500','2000'])
 ax.set_xlabel('Начальный отступ от U, мкм')
 ax.set_ylabel('Разность времени, мкс')
 ax.legend(loc='center left',frameon=False,fontsize=9)
a.set_ylim(1,5000);b.set_ylim(.06,50)
fig.savefig('timing.pdf')

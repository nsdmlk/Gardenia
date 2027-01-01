import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import ndtr
matplotlib.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"pdf.fonttype":42})
r={x['law']:x for x in csv.DictReader(open('moving.csv')) if x['method']=='FV' and x['n']=='192' and x['R']=='100'}
names=['exp','linear','G8','unknown','sat']
res=[float(r[k]['risk_up_pct']) if k!='unknown' else 100*ndtr((.2-float(r['linear']['h_pp'])+float(r['exp']['c_pp']))/.45) for k in names]
fig,ax=plt.subplots(figsize=(7.8,2.35),layout='constrained')
ax.axvline(5,color='#456275',linestyle='--',lw=1)
for j,x in enumerate(res):
 col='#00716a' if x<=5 else '#ac4c25'
 ax.plot([5,x],[j,j],lw=2.5,color=col)
 ax.scatter([x],[j],s=46,color=col,zorder=3)
 ax.text(x+(.064 if x>5 else -.064),j,('%.3f'%x).replace('.',','),va='center',ha='left' if x>5 else 'right',color=col)
ax.set_yticks(range(5),['Экспонента E','Линейный L','Исходный G8','L или E','Насыщение S'])
ax.set(xlim=(3.6,7.06),ylim=(4.5,-.5),xlabel='Худшая из двух вероятностей ошибки, %')
ax.spines[['top','right','left']].set_visible(False)
ax.tick_params(axis='y',length=0)
fig.savefig('diagnostic.pdf')


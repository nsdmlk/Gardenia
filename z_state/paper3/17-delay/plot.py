"""Recreate figure from the two scans."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter

here = Path(__file__).resolve().parent
def read(name):
    with (here/name).open() as stream:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
rows = read("scan.csv")
fine = read("refinement.csv")[-6:]
def crossing(a,b,key,target):
    return a["delay_us"]+(b["delay_us"]-a["delay_us"])*(target-a[key])/(b[key]-a[key])
x1 = crossing(fine[1],fine[2],"robust_ns",0.)
x2 = crossing(fine[4],fine[5],"saving_pct",1.)
blue,red,ink,green = '#1765a2','#ba4b21','#142f43','#097663'
plt.rcParams.update({"font.size":10,"text.color":ink,"axes.labelcolor":ink,
    "axes.spines.right":False,"axes.spines.top":False,"axes.edgecolor":"#98aeba",
    "xtick.color":ink,"ytick.color":ink,"axes.titleweight":"bold"})
fig,axs=plt.subplots(1,3,figsize=(13,4.4))
fig.subplots_adjust(left=.06,right=.985,bottom=.22,top=.75,wspace=.28)
fig.text(.06,.91,"Как задержка ECCD меняет выбор длительности импульса",fontsize=16,weight="bold")
fig.text(.06,.835,"Свободное остывание до включения  •  τ = 276,18 мкс  •  начальная ширина на 3 мкм выше порога",fontsize=10)
for ax, title, key, limit, color, ylabel in zip(axs,
        ["А   Разделение при ±1%","Б   Выигрыш по длительности","В   Только форма профиля"],
        ["robust_ns","saving_pct","shape_gap_ps"],[28,560,140],[blue,green,blue],
        ["Запас, нс","Сокращение, %","Разность порогов, нс"]):
    series=sorted((row["delay_us"], row[key]/(1000 if key=="shape_gap_ps" else 1))
                  for row in rows if row["delay_us"]<=limit)
    x,y=zip(*series)
    ax.set_title(title,loc="left",fontsize=11,pad=12)
    ax.set_ylabel(ylabel)
    ax.set_xlabel("Задержка, мкс")
    ax.set_xlim(0,limit)
    ax.grid(axis="y",color="#dfe8ec",lw=.8)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:f"{v:g}".replace(".",",")))
    ax.plot(x,y,'o-',ms=4,lw=1.9,color=color,clip_on=False,zorder=4)
for ax,x,y,lab in [(axs[0],x1,0,"11,1 мкс"),(axs[1],x2,1,"204 мкс")]:
    ax.axhline(y,color=red,ls='--',lw=1.2)
    ax.axvline(x,color=red,ls=':',lw=1.3)
    ax.annotate(lab,(x,y),xytext=(9,19),textcoords="offset points",color=red,weight="bold")
    ax.scatter(x,y,color=red,s=28,zorder=6)
axs[0].set_ylim(-175,133)
axs[1].set_ylim(0,2.3)
axs[2].set_ylim(1.9,2.9)
axs[2].annotate("2,75 нс",(fine[3]["delay_us"],fine[3]["shape_gap_ps"]/1000),
                xytext=(10,6),textcoords="offset points",color=blue,weight="bold")
fig.text(.06,.037,"А, Б — два разных пика перегрева. В — одинаковые пик и среднее. Точки показывают расчёты, линии соединяют их для наглядности.",fontsize=9)
fig.savefig(here/"delay.png",dpi=165)

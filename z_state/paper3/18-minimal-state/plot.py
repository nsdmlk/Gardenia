"""Render the profile-class comparison from the saved solver output."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter

folder=Path(__file__).resolve().parent
def load(name,n):
    with (folder/name).open() as file:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(file)
                if float(row["n"])==n]

data=load("profiles.csv",96)
grad=load("gradient.csv",384)
extra=[r for r in load("refined.csv",384) if r["rtol"]==2e-11]
ink="#153248"
plt.rcParams.update({"font.size":10,"text.color":ink,"axes.labelcolor":ink,
                     "axes.spines.right":False,"axes.spines.top":False,
                     "axes.edgecolor":"#adc1cc","xtick.color":ink,"ytick.color":ink})
fig,(ax,zoom)=plt.subplots(1,2,figsize=(11.7,4.7),gridspec_kw={"width_ratios":[1,1]})
fig.subplots_adjust(top=.75,bottom=.22,wspace=.25,left=.072,right=.98)
fig.text(.07,.91,"Когда можно выбрать импульс без данных о температуре?",weight="bold",fontsize=16)
fig.text(.07,.84,"Максимальный перерасход при одной длительности для всех профилей класса  •  P = 1,9  •  без диагностических проб")
for a in (ax,zoom):
    a.set_xlabel("Задержка ECCD, мкс")
    a.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:f"{v:g}".replace(".",",")))
    a.axhline(1,color="#647988",ls="--",lw=1.25)
    a.grid(axis="y",color="#e0e8ec",lw=.7)
ax.set_ylabel("Перерасход, %")
ax.set(xlim=(0,420),ylim=(0,3.1))
zoom.set(xlim=(190,292),ylim=(.71,1.34))
for label, colour, key, values, crossing in [
        ("Вогнутые профили","#1464a0","full_pct",data+extra,273.94),
        ("Градиент до 1,8 м⁻¹","#be5a22","excess_pct",grad,230.94),
        ("Два косинуса","#008269","hc_pct",data+extra,206.61)]:
    xy=sorted((r["delay_us"],r[key]) for r in values if r["delay_us"]<600)
    x,y=zip(*xy)
    for a in (ax,zoom):
        a.plot(x,y,'o-',lw=1.8,ms=3.7,color=colour,label=label)
    zoom.vlines(crossing,.71,1,linestyles=":",lw=1.2,color=colour)
    zoom.scatter([crossing],[1],s=40,color=colour,zorder=5)
    zoom.text(crossing,.745,f"{crossing:.0f}",color=colour,ha="center",weight="bold",bbox={"fc":"white","ec":"none","pad":1})
ax.legend(loc="upper right",frameon=False,fontsize=9)
zoom.text(290,1.28,"Пересечение уровня 1%",weight="bold",ha="right")
fig.text(.07,.045,"Численные оценки. Точки соединены отрезками. При меньшем допустимом перерасходе температурные данные нужны дольше.",fontsize=9)
fig.savefig(folder/"dimension.png",dpi=155)

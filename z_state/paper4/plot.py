"""Plot the gradient-limited reversal. Lines between samples only guide the eye."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

here = Path(__file__).resolve().parent
with (here/"pairs.csv").open() as stream:
    rows = [r for r in csv.DictReader(stream) if r["n"]=="400"
            and r["name"]=="reversal" and r["group"]=="gradient"]
t = np.array([float(r["delay_us"]) for r in rows])
diff = np.array([1000*(float(r["right_us"])-float(r["left_us"])) for r in rows])
ink, teal, orange = "#172c46", "#006e68", "#ae4618"
plt.rcParams.update({"font.size":10, "text.color":ink, "axes.labelcolor":ink,
                     "axes.spines.top":False, "axes.spines.right":False,
                     "xtick.color":ink, "ytick.color":ink, "axes.edgecolor":"#b3c3cb"})
fig,(ax,bx)=plt.subplots(1,2,figsize=(10.2,4.1),layout="constrained",
                         gridspec_kw={"width_ratios":[1,1.35]})
x = np.linspace(0,1,501)
ax.plot(x,.9*(1-x),color=teal,lw=2.6,label="A  ·  треугольник")
ax.plot(x,.6075*np.minimum(1,(1-x)/.42),color=orange,lw=2.6,label="B  ·  плато")
ax.set(xlabel="Радиус от центра до края, u",ylabel="Перегрев, % от температуры края",
       xlim=(0,1),ylim=(0,1.17))
ax.legend(frameon=False,loc="upper right")
ax.set_title("Начальные профили",loc="left",fontweight="bold",pad=12)
bx.set_title("Разность длительностей B − A",loc="left",fontweight="bold",pad=12)
bx.axhline(0,color=ink,lw=1.)
bx.plot(t,diff,ls="--",lw=1.3,color="#758ba1")
bx.scatter(t,diff,c=np.where(diff>0,teal,orange),s=44,zorder=3)
bx.set(xlabel="Задержка включения ECCD, мкс",ylabel="Разность, нс",
       xlim=(-22,575),ylim=(-28,33))
bx.annotate("−19,91 нс", (t[0],diff[0]),xytext=(10,-4),textcoords="offset points",
            color=orange,fontweight="bold")
bx.annotate("+20,88 нс", (t[3],diff[3]),xytext=(0,10),textcoords="offset points",
            ha="center",color=teal,fontweight="bold")
for a in (ax,bx):
    a.grid(axis="y",color="#e2e8ee")
    a.set_axisbelow(True)
fig.savefig(here/"reversal.png",dpi=160)

from pathlib import Path
import csv,numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
root=Path('evidence/z_state/paper3')
def rows(key,file):
 return (next(root.glob(key+'-*'))/file).read_text().splitlines()
teal,rust,ink='#00756f','#b34524','#1a3652'
mpl.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
def setup():
 fig,ax=plt.subplots(1,2,figsize=(8.5,2.45),layout='constrained')
 for a in ax:a.grid(axis='y',alpha=.22);a.set_axisbelow(True)
 return fig,*ax
f,a,b=setup()
x=np.linspace(0,1,501);y=np.cos(np.pi*x/2);v=.16*y*(1-y*y)*(5*y*y-2)
a.plot(x,v,color=ink)
for c,t in [(teal,v>=0),(rust,v<=0)]:a.fill_between(x,v,where=t,color=c,alpha=.3)
a.set(xlabel='Normalized radius',ylabel='Excess difference (% of Ts)')
z=list(map(float,rows('02','widths.csv')[3].split(',')[5:]))
b.bar(['0.1','1','5'],z,color=teal,width=.55)
b.set(xlabel='Time (ms)',ylabel='Width difference (nm)')
f.savefig('shape.pdf')
f,a,b=setup()
data=list(csv.DictReader(rows('05','paths.csv')))
for kind,c in [('cold',ink),('hot',rust)]:
 r=[q for q in data if q['profile']==kind and q['kind']=='pulse' and q['n']=='96' and q['p']=='0.1']
 t,w,u=np.array([[float(q[k]) for k in ('time_s','width_mm','from_root_nm')] for q in r]).T
 a.plot(t*1000,u,color=c,label=kind);b.plot(t,w,color=c)
a.set(xlim=(.2,1.2),ylim=(-6,24),xlabel='Time (ms)',ylabel='Width minus U (nm)')
a.axhline(0,color='gray',ls='--');a.legend(frameon=False)
b.set(xlabel='Time (s)',ylabel='Full width (mm)',xlim=(0,60))
f.savefig('pulse.pdf')
f,a,b=setup()
for i,(name,k) in enumerate([('Centred','5 0 0 0 '),('Shifted','5 4 0 0 '),('Shared','5 4 0.1 0 '),('Overlap','5 4 0 0.5 ')]):
 lo,hi=[100*float(next(t for t in rows('19',file+'.txt') if t.startswith(tag+' '+k)).split()[j]) for file,tag,j in [('robust','lower',-1),('results','map',9)]]
 assert lo<hi
 a.plot([i,i],[lo,hi],color=ink,lw=2);a.scatter([i,i],[lo,hi],c=[teal,rust],zorder=3)
a.set(xticks=range(4),xticklabels=['Centred','Shifted','Shared','Overlap'],ylabel='Worst miss (%)',xlim=(-.5,3.5))
for angle,c in [('10',teal),('20',rust)]:
 z=[l.split() for l in rows('19','location.txt') if l.startswith('location 128 0 0 ') and l.split()[5]==angle]
 b.plot([int(r[4]) for r in z],[100*float(r[-1]) for r in z],'o-',color=c,label=angle+'°')
for u in (a,b):u.axhline(5,ls='--',color='gray')
b.set(xlabel='Frequency error bound (Hz)',ylabel='Miss bound (%)',xticks=range(4))
b.legend(frameon=False)
f.savefig('phase.pdf')

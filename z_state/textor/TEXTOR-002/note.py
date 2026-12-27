import numpy as np, matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
navy='#162F47';green='#007568';muted='#476074';orange='#BE5025';pale='#EBF5F3'
def read(f):return np.loadtxt(f+'.csv',delimiter=',',skiprows=1).T[:2]
def at(f,t):return np.interp(t,*read(f))*100
B=np.median(at('before',np.arange(-46,-3,2))); Y=at('peak',0)
late=at('peak',np.arange(10,75,2))
assert [round(x,2) for x in (B,Y,np.median(late),np.sqrt(np.mean((late-B)**2)))]==[5.67,13.98,5.09,.91]
W,H=595,842
pdf=PdfPages('Gardenia_TEXTOR_Classen.pdf',metadata=dict(Title='Electron temperature peaking in TEXTOR after ECRH switch-off',Author='Maksim | Gardenia Research Project'))
def tx(x,y,s,size=10,c=navy,b=False,**kw):
 return fig.text(x/W,1-y/H,s,va='top',fontsize=size,color=c,weight='bold' if b else 'normal',**kw)
def rect(x,y,w,h,col):fig.add_artist(Rectangle((x/W,1-(y+h)/H),w/W,h/H,transform=fig.transFigure,color=col,lw=0,zorder=-1))
def para(y,s,x=40,width=515,size=10.4,c=navy):
 line='';prop=FontProperties(size=size)
 for word in s.split():
  nxt=(line+' '+word).strip()
  if TextToPath().get_text_width_height_descent(nxt,prop,False)[0]>width:
   tx(x,y,line,size,c);y+=size*1.4;line=word
  else:line=nxt
 tx(x,y,line,size,c);return y+size*1.4
def page(i,title):
 global fig
 fig=plt.figure(figsize=(W/72,H/72))
 tx(40,29,'GARDENIA    /    TEXTOR',9,green,True);tx(555,29,'TECHNICAL NOTE     •     0'+str(i)+' / 02',8,muted,True,ha='right')
 rect(40,46,515,1,green);tx(40,61,title,21,navy,True)
 rect(40,796,515,.6,'#ABC5CA');tx(40,805,'Maksim   /   Gardenia Research Project',8.5,muted)
 tx(555,805,'For discussion with Dr Ivo Classen',8.5,muted,ha='right')
def axis(x,y,w,h):
 a=fig.add_axes([x/W,1-(y+h)/H,w/W,h/H]);a.tick_params(length=0,labelsize=8,colors=muted,pad=4)
 a.grid(axis='y',color='#dce4e8',linewidth=.6);a.set_axisbelow(True);return a
page(1,'Temperature peaking in TEXTOR')
tx(40,97,'Why does the reported signal remain near 5% after ECRH switch-off?',12,green,True)
para(124,'We digitized the two time windows in Fig. 2 of the 2006 EPS paper [1]. The relative electron temperature peaking was already near 5% before heating. We would like to understand how much of this signal reflects the island temperature profile and how much arises during reconstruction.')
tx(40,189,'01    Published traces around the two switching events',12,navy,True)
for i,(f,lim,lab) in enumerate([('before',(-48,36),'ECRH on at 2.200 s'),('peak',(-16,76),'ECRH off at 2.900 s')]):
 x=66+259*i; a=axis(x,240,225,135);t,y=read(f)
 a.plot(t,y*100,color=navy,lw=1.35);a.axhline(B,color=green,ls='--',lw=1.2);a.axvline(0,color=orange,lw=.9)
 a.set(xlim=lim,ylim=(0,28),yticks=[0,5,10,15,20,25]);a.set_xlabel('Time from switch (ms)',fontsize=8.5,color=muted)
 if i==0:a.set_ylabel('Peaking (%)',fontsize=9,color=muted)
 tx(x,215,lab,10,navy,True)
tx(40,418,'Solid lines show the digitized curves. The dashed line marks the pre-heating median.',9,muted)
rect(40,445,515,25,navy)
for x,s in zip([50,265,362,466],['Window','Median','P10–P90','Width¹']):tx(x,452,s,9,'white',True)
for i,row in enumerate([['Before on, −46 to −4 ms','5.67%','5.26–6.05%','122 mm'],['After off, +4 to +20 ms','5.60%','5.19–6.29%','73 mm'],['After off, +10 to +74 ms','5.09%','4.11–6.10%','117 mm']]):
 y=470+25*i
 if i%2==0:rect(40,y,515,25,'#eff4f7')
 for x,s in zip([50,265,362,466],row):tx(x,y+7,s,9.4,navy,x==265)
para(555,'¹ Median full island width from the red width trace. Values were read on a 2 ms grid. Percentiles describe the plotted lines, not confidence intervals. The two post-heating windows overlap. Digitized values are approximate and do not represent independent raw samples.',size=9,c=muted)
rect(40,611,515,87,pale)
tx(52,623,'A baseline check independent of the decay curve',10.5,green,True)
para(644,'Over +10 to +74 ms, the RMS deviation is 5.15 percentage points from zero and 0.91 points from the pre-heating median. This comparison does not identify the physical origin of the baseline.',52,490,10)
tx(40,719,'Question for the experimental team',11,green,True)
para(741,'When the island profile was nearly flat, how were the O-point and separatrix temperatures selected? Could selecting extrema produce a positive difference even without localized heating?')
pdf.savefig(fig);plt.close(fig)
page(2,'Can the decay be resolved?')
para(99,'After switch-off we assume a fixed slab of full width W, constant edge temperature and no residual source. For the electron temperature excess θ relative to the edge, the slowest diffusion mode gives')
rect(40,155,515,47,pale)
tx(56,167,r'$\partial_t\theta=D\,\partial_r^2\theta,\qquad \theta(\pm W/2,t)=0,\qquad \tau_1=\frac{W^2}{\pi^2 D}=0.232\ \mathrm{ms}$',13,green)
para(215,'We used W = 60 mm near switch-off and the existing Gardenia value D = 1.576 m²/s. This effective diffusivity was fixed before comparison with TEXTOR. The first-mode time is a model prediction, not a measured decay constant.')
tx(40,274,'02    Effect of assigning a time to a 2 ms reconstruction',12,navy,True)
t=np.linspace(0,8,501);tau=(60/124.7)**2
def area(z):return np.minimum(z,0)+tau*(-np.expm1(-np.maximum(z,0)/tau))
a=axis(68,314,285,144);u,v=read('peak')
a.plot(u,100*v,color=navy,lw=1.7);a.fill_between(t,B+(Y-B)*(area(t+2)-area(t))/2,B+(Y-B)*(area(t)-area(t-2))/2,color='#f3cc9b')
a.plot(t,B+(Y-B)*np.exp(-t/tau),color=orange,lw=1.5);a.axhline(B,color=green,ls='--',lw=1)
a.set(xlim=(-2,8),ylim=(4,15),yticks=[4,6,8,10,12,14]);a.set_ylabel('Peaking (%)',fontsize=9,color=muted);a.set_xlabel('Time from switch-off (ms)',fontsize=9,color=muted)
for i,(col,s) in enumerate([(navy,'Digitized EPS trace'),(orange,'First mode + baseline'),('#f3cc9b','2 ms averaging range'),(green,'Pre-heating median')]):
 rect(373,318+i*18,13,4,col);tx(392,315+i*18,s,9,navy)
para(397,'At +3 ms the plotted line is near 6.9%. The latest trailing-window estimate is 5.7%. The plotted line may interpolate between frames.',373,181,9.2,muted)
tx(40,503,r'$Y(t)=B+(Y_0-B)\,e^{-\max(t,0)/\tau_1},\qquad \overline{Y}(t)=\frac{1}{T}\int_{t-T}^{t}Y(s)\,ds$',12,navy)
para(537,'B = 5.67% and Y₀ ≈ 14% are read from Fig. 2. Shading spans leading and trailing averages with T = 2 ms. This illustrative test does not reproduce the actual reconstruction. At 500 Hz poloidal rotation, one frame spans 8.6 model decay times despite 5 µs channel sampling [2].',size=9.7)
tx(40,598,'What would settle the comparison?',12,green,True)
para(622,'Could you confirm the discharge number for EPS Fig. 2 and thesis Fig. 9-3, and whether frame times mark the start, centre or end of a rotation? We have not verified whether #99183 is the relevant shot.',size=10)
para(673,'If available, synchronized O-point and separatrix temperatures, island width, ECRH power and frame times for 2.15–2.25 s and 2.85–3.00 s would allow a direct check. Raw ECEI signals and the DED phase would help us examine reconstruction effects.',size=10)
tx(40,737,'SOURCES    /    Click to open',8,muted,True)
tx(40,754,'[1]  EPS 2006, P-2.169. 2-D ECE Temperature Measurements inside Tearing Modes, Fig. 2.',8.6,green,url='https://info.fusion.ciemat.es/OCS/EPS2006/pdf/P2_169.pdf#page=2')
tx(40,772,'[2]  I. G. J. Classen (2007). Imaging and Control of Magnetic Islands in Tokamaks, Chs. 7 and 9.',8.6,green,url='https://doi.org/10.6100/IR627226')
pdf.savefig(fig);plt.close(fig);pdf.close()

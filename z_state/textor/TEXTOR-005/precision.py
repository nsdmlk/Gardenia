import numpy as np, csv
out=[]
for f,w in [('before','width_on'),('fig93_0','fig93_2')]:
 t,y=np.loadtxt(f+'.csv',delimiter=',',skiprows=1).T[:2]
 tw,v=np.loadtxt(w+'.csv',delimiter=',',skiprows=1).T[:2]
 tp=t[np.argmax(y)]
 print(f,tp,np.interp([0,4,6,12,tp],tw,v)*1000)
 for k in csv.DictReader(open('sensitivity.csv')):
  if k['trace']!=f or k['case']!='any':continue
  h,s,Y,P,c=[float(k[n]) for n in ['time_ms','shift_ms','Y','P','c']]
  r=min(1.,(1+Y)/(c*(1+P)))
  eps=(1-np.sqrt(r))/(1+np.sqrt(r))
  out.append([f,h,s,Y,P,c,100*eps,np.interp(h+s,tw,v)*1000])
  if s==0 and h==12:print('epsilon%',100*eps)
with open('precision.csv','w',newline='') as o:
 a=csv.writer(o);a.writerow('trace time_ms shift_ms Y P c necessary_pct W_mm'.split());a.writerows(out)

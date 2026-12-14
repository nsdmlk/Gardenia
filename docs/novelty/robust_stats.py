from robust import *
from collections import Counter
with open(root/'robust.csv') as fp:
    rr=list(csv.reader(fp))[1:]
print(Counter(a[6] for a in rr))
for mode in ['base','core','full','close']:
    a=np.array([list(map(float,row[8:])) for row in rr if row[6]=='ok' and (mode=='full' or mode=='close' and float(row[9])<=5 or mode=='core' and row[3:6]==['1']*3 or mode=='base' and row[:6]==['local','unit_m','1','1','1','1'])])
    print(mode,len(a),np.round(a.min(0),5),np.round(a.max(0),5))
    print('both signs, gain>1, ratio',sum((a[:,6]>0)&(a[:,7]<0)),sum(a[:,4]>1),np.round([min(a[:,10]/a[:,9]),max(a[:,10]/a[:,9])],3))
for i in [9,16]:
    print(min((a for a in rr if a[6]=='ok'),key=lambda a:float(a[i])))
for tol in [3,5,10,20,1e9]:
    sub=[a for a in rr if a[6]=='ok' and float(a[9])<=tol]
    print(tol,len(sub),len(set(tuple(a[:6]) for a in sub)),min(float(a[16]) for a in sub),max(float(a[16]) for a in sub),sum(float(a[12])<1 for a in sub))

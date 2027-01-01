from solve import *
rows=[]
for n in [32,64,128]:
 row=[]
 for method in ['FV','FE']:
    for edge in [.0001,.001]:
        g=pair(n,method,edge)
        assert g<-.04 if edge==.0001 else g>.10
        row.append(g)
 rows.append(row)
assert max(abs(np.subtract(rows[2],rows[1])))<.001
assert max(abs(np.subtract(rows[2][:2],rows[2][2:])))<.001
for frac in [.125,.25,.375]:
 for mid in [.0014,.006]:
    pair(64,'FV',.0001,frac=frac,mid=mid)
pair(64,'FV',.0001,sweep=0)
pair(64,'FV',.075025,core=.075025)
a,b=.0001,.001
for i in range(10):
 c=(a+b)/2
 if pair(64,'FV',c)>0:b=c
 else:a=c
print('bracket',a,b)

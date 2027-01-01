"""Repeat only the 25 closest points to each decision boundary for every horizon."""
import pandas as pd
import numpy as np
from scan import *
x=pd.read_csv(out/'scan.csv')
keys=['W_mm','chi','power','offset_mm']
cols=['width_pct','width_nm','max_theta_pct']
blocks=[]
for h,g in x.groupby('ms'):
    for c,t in zip(cols,[5,1000,10]):
        blocks.append(x.loc[(g[c]-t).abs().nsmallest(25).index,keys])
z=pd.concat(blocks).drop_duplicates()
rows=[]
for (w,c),g in z.groupby(keys[:2]):
    r=scan(w,c,g[keys[2:]].values.tolist(),192,2000)
    rows.extend(r)
y=pd.DataFrame(rows)
y[keys+['ms']+cols].to_csv(out/'near.csv',index=False)
v=x.set_index(keys+['ms'])
a=y.set_index(keys+['ms'])
for c,t in zip(cols,[5,1000,10]):
    b=v.loc[a.index,c]
    print(c,((b>t)!=(a[c]>t)).sum(),(b-a[c]).abs().max())
v.update(a[cols])
for h,g in v.groupby('ms'):
    b=g[g.max_theta_pct<=10]
    print(h,len(g[g.width_pct>5]),len(b),len(b[b.width_pct>5]),len(b[(b.width_pct>5)&(b.width_nm>=1000)]))

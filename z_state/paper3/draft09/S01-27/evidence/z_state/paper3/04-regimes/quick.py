"""Quick audit of supplied CSVs plus a fresh spectral run at the main point."""
from focus import local
from scan import out
import pandas as pd
def read(n):return pd.read_csv(out/(n+'.csv'))
def passed(a,name):
    return ((a[name+'_pct']>5)&(a[name+'_nm']>=1000)&(a.max_theta_pct<=10)).sum()
x=read('scan')
k=['W_mm','chi','power','offset_mm','ms']
assert len(x)==7000 and not x.duplicated(k).any()
x=x.set_index(k)
x.update(read('near').set_index(k))
assert [passed(g,'width') for h,g in x.groupby('ms')]==[0,27,58,48,19]
assert [(g.width_pct>5).sum() for h,g in x.groupby('ms')]==[1400,1195,1063,700,196]
y=read('focus')
assert len(y)==3600 and [passed(y,s) for s in 'abc']==[144,22,0]
b=read('neighbors')
assert len(b)==81 and passed(b,'b')==81
v=read('validation').query('cells==256 and stiff==0')
assert (v.fine_nm-v.gain_nm).abs().max()<.049
g=v.query('W_mm==100 and offset_mm==0 and ms==5').set_index('profile').gain_nm
y=local(100,.2,[(.3,0)],160,1000)[0]
assert abs(g.high-g.low-y['b_nm'])<.01 and 5.277<y['b_pct']<5.279
t=read('threshold').query('W_mm==100 and chi==0.2 and offset_mm==0 and nx==160')
assert len(t)==3 and abs(t.low_for_5pct.max()-1.92271)<.0001
print("OK",y['b_nm'],y['b_pct'],b.b_nm.min(),b.b_pct.min())

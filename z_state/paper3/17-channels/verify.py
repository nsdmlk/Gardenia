from channels import *
import numpy as np
from scipy.stats import norm
from scipy.integrate import quad
import sys
grid()
a,b=bound(6,.08,.1,.25)
assert a+D('.07')<D('.1395')<b-D('.07')
for c,t,e in [('.4','.001657','.000270'),('.08','.001753','.000318')]:
    _,_,H,B,_,_=cert(15,4,25,c)
    margin=D('.000965')+2*D(e)
    assert B+margin<D(t)<H-margin
for d in range(15,31):
    print('step',d,float(cert(15,4,d)[-1].mid)*1e6)
assert max(range(15,31),key=lambda d:float(cert(15,4,d)[-1].mid))==23
sig=15/np.sqrt(8*np.log(2))
for mu,cos in [(4,True),(21,False),(25,False)]:
    h=8.25349258 if cos else 8.2695
    exact=quad(lambda x:norm.pdf(x,mu,sig)*(np.cos(np.pi*x/(2*h)) if cos else 1),-h,h,epsabs=1e-14)[0]
    lo=integral(15,mu,cos,512)
    print(mu,exact,float(lo.a),float(lo.b))
    assert float(lo.a)<exact<float(lo.b)
data=np.loadtxt(sys.argv[1],usecols=(0,2,3,4,5,6,7,8,9,10,11))
assert data.shape==(12,11)
for row in data:
    if row[1]>.001:continue
    H,C=row[5:8],row[8:]
    diff=H-C
    shift=(diff.min()+diff.max())/2
    h=1+H-shift/2
    c=1+C+shift/2
    gain=(c-h)/(h+c)
    assert np.max(abs(gain))<.00088 and np.allclose((1+gain)*h,(1-gain)*c,rtol=0,atol=1e-14)
    sigma=(300e6*1e-5)**(-.5)
    dist=np.linalg.norm(diff-diff.mean())/sigma
    err=norm.cdf(-dist/2)
    assert abs(row[4])/4<.0005 and err>.46
    print('collision',int(row[0]),max(abs(gain)),abs(row[4])/4,dist,err)
assert np.max(abs(data[8:10,2:4]-data[10:,2:4]))<2e-7

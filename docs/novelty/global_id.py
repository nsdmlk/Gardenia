"""Interval certificate with mpmath 1.3.0. Saved U, tau are fixed inputs."""
from mpmath import iv
import numpy as np
from eccd_inverse import U,X,Y,labels,grid,tau,root,csv,brentq
iv.dps=25
I=iv.mpf
a=I('1.9')
rs=a/iv.sqrt(6)
bt=rs*I('5.51')/(I('1.5')*I('6.2'))
d=I('.01904')
scale=1000*I(str(tau))/rs**2
def enclose(i,delayed,n=512,active=False):
    left,right=[I(str(U[1,j]) if delayed else labels[j][0]) for j in (i,i+6)]
    step=(right-left)/n
    current=iv.pi**I('1.5')*rs*d*110200
    factor=16/iv.pi*4*iv.pi*I('1e-7')*current*iv.exp(-(I(labels[i][1])/d)**2)/(rs*bt)
    total=I(0)
    for j in range(n):
        u=left+I([j,j+1])*step
        h=3/rs+u/(I('2.44')*a*a)-iv.sqrt(rs/I('6.2'))/2/u*(
           u*u/(u*u+(rs/100)**2)+u*u/(u*u+28*(rs/50)**2)-(I('.015')*rs/u)**2)
        b=iv.exp(-d/u)
        k=factor*(I('.07')*(u/d)**2*(1-b)+I('.34')*b)/u**2
        assert k>0 and h>0
        if delayed:
            lo,hi={24:('.31','.38'),10:('.57','.71'),36:('.40','.47'),22:('.82','.98')}[i]
            assert h/k>I(lo) and h/k<I(hi)
        total+=scale*step/(k if delayed and not active else k+h)
    return total

def main():
    ratios=[]
    for i,lo,hi in [(24,'.05','.065'),(10,'.026','.042'),(36,'.064','.071'),(22,'.048','.055')]:
        M=enclose(i,True)
        c=(enclose(i,False)-int(round(X[i+6]-X[i])))/M
        c+=I([-1,1])/M
        print(i,M,c)
        assert c>I(lo) and c<I(hi)
        delta=enclose(i,True,active=True)-c*M
        ratios.append((int(round(Y[i+6]-Y[i]))+I([-1,1]))/delta)
    print(ratios)
    assert ratios[0]>ratios[1] and ratios[2]<ratios[3]
    w,d0,r=grid(48)
    def T(g):
        return (w[60:]/(d0[60:]*np.asarray(g)[...,None]+r[60:])).sum(1)
    x=(w[:60]/(d0[:60]+r[:60])).sum(1)
    def anchored(g):return X+2000+T(g)-x
    def angle(v):return np.arctan2(v[16]-v[10],v[30]-v[24])
    def recover(v):
        g=brentq(lambda g:angle(anchored(g))-angle(v),.8,1.2)
        z=anchored(g)
        b=(v[30]-v[24])/(z[30]-z[24])
        return g,b,v-b*z
    for g0 in [.81,.95,1,1.05,1.19]:
        g,b,offset=recover(350+1.01*anchored(g0))
        assert abs(g-g0)<1e-9 and abs(b-1.01)<1e-9 and max(abs(offset-350))<1e-5
    g,b,offset=recover(Y)
    print('first pair fit',g,b,offset[42]-offset[36])
    print('angles',angle(anchored(.8)),angle(Y),angle(anchored(1.2)))
    gs=np.array([brentq(lambda g:T(g)[i]-T(1)[i]-100,.8,1.2) for i in range(60)])
    print(gs.min(),gs.max(),max(abs(anchored(gs)-anchored(1)-100)))
    assert max(abs(anchored(gs)-anchored(1)-100))<1e-5
    with (root/'global_alias.csv').open('w',newline='') as fp:
        out=csv.writer(fp)
        out.writerow('W0_m offset_m scenario gain synthetic_clock_ms synthetic_gain_ms'.split())
        for label,g,v1,v2 in zip(labels,gs,anchored(1)+100,anchored(gs)):
            out.writerow([*label,g,v1,v2])
if __name__=='__main__':main()


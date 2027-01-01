from geo import *
from constants import B
L=D('.00001');chi=D('.1');P=D('.09975');p=D('.09025');A=D('.009');c=D('.00002')
q=D('4.365363490834583')
def Q(d):return 1000*q/d/sq(pi)
def mode(w,d,b):
 n=140;total=0
 for j in range(n):
    x=(D(j)+D('.5'))/n
    total+=I.cos(pi*x/2)*sum(E(-((x*w*500+s*b)/d)**2) for s in [-1,1])/2
 return w*1000/(d*sq(pi))*(total/n+box(-6,6)/(24*n*n))
def R(w):
 a=chi*pi*pi*L/w**2
 return (1-E(-a))/a
def lo(d,b): # fixed beam, lower via Cauchy and heat loss
 bb=B(u,d,b);m=u*1000/(d*sq(pi))
 loss=2*chi*L/(3*(d/1000)**2)+4*sq(chi*L/pi)/u*8/15
 return D('293.98')*Q(d)*L/2*F*(bb*bb/m-m*loss)
def hi(w,d,b,peak):
 return D('294.4')*Q(d)*L/2*B(w,d,b)*E(-(b/d)**2)*(F+3*peak)
def heat():
 assert (E(-D(1))-E(-E(D('.08'))))*100>D('2.9398')
 assert c+3*P*Q(D(16))*L<D('.0005')
 assert A+3*P*Q(D(16))*L<D('.01')
 assert 3*D('.05')*P*L*D('.536')*(F+D('.03'))/F*10**6<D('.085')
 assert D('3.6')<chi*pi**2/Z**2/1000<chi*pi**2/u**2/1000<D('3.63')
 assert D('1.05')*D('294.4')*D('.536')*4/pi*D('.0005')*E(-D('3.6')*D('46.59'))<D('1e-7')
 def check(title,*args):
    out(title,*args)
    lim=limits[title]
    for a0,b0 in zip(args,lim):
        assert a0<D(str(b0)) if b0>0 else a0>D(str(b0))
 limits={'self C upper,H wide lower,H lower':(.00188,-.00071,-.00233),'witness H self upper C lower':(.000155,-.00090),'hot negative and residual':(1.0,),'cold first':(.00219,),'witness C1,C2':(.002,.03567),'witness H3 residual each':(.00916,),'witness H1,H2,H3':(.46896,.47,.47434),'lower hot 30':(.47,),'lower hot 28.25':(.5,)}

 # scalar bounds used in comparisons for d,b boxes
 # lower bb^2/m using mmax and maximum loss
 def lower(dl,dh,b):
    bb=B(u,dh,b);m=u*1000/(dl*sq(pi))
    loss=2*chi*L/(3*(dl/1000)**2)+4*sq(chi*L/pi)/u*8/15
    return D('293.98')*Q(dh)*L/2*F*(B(u,dl,b)**2/m*dl/dh-m*loss)
 wc=0;wh=1;wn=1
 for i in range(56):
    dl=D(16)+D(i)/4;dh=dl+D('.25')
    for j in range(10):
        bl=D(j)/2;bh=bl+D('.5')
        def upper(dl,dh,bl,peak):
            y=2*(1-2*(bh/dl)**2)*(Z*500/dh)**2
            s=Z*1000/dl/sq(pi)*E(-2*(bl/dh)**2)*(2+E(-y))/3
            return D('294.4')*Q(dl)*L/2*min(s,B(Z,dl,bl)*E(-(bl/dh)**2))*(F+3*peak)
        V=D('.04')
        dl2=max(D(16),dl-V);dh2=min(D(30),dh+V);bl2=max(D(0),bl-V);bh2=min(D(5),bh+V)
        # use gain slope and endpoints
        r=D('1.4')/48
        upperC=max(a*P*(1-r)*upper(dl,dh,bl,D('.0005'))+D('1.05')*P*r*hi(Z,D(16),D(0),D('.0005'))-(a-D('.0014'))*p*lower(dl2,dh2,bh2) for a in [D('.95'),D('1.05')])
        lowerH=min(a*p*(1-r)*lower(dl,dh,bh)-(a+D('.0014'))*P*upper(dl2,dh2,bl2,D('.01')) for a in [D('.95'),D('1.05')])
        wc=max(wc,upperC.b);wn=min(wn,lowerH.a)
        if dl>=D('28.25'):wh=min(wh,lowerH.a)
 check('self C upper,H wide lower,H lower',wc,wh,wn)
 w=D('.016511')
 assert D('3')*E(D('.41')*D('.049'))<D('4')
 assert D('.01650698517')+D('.000004')<w
 # witness H upper & C lower, holds all x,T
 hh=D('.95')*(p*hi(w,D(30),D('3.8'),D('.01'))-P*lo(D(30),D(5)))
 cc=P*(D('.75')*D('1.05')*lo(D(16),D('4.28'))+D('.25')*D('1.002')*lower(D(16),D('17.2'),D(5)))-D('1.05')*p*D('294.4')*Q(D(16))*L/2*B(w,D(16),D('4.28'))*(F+D('.0015'))*E(-(D('4.28')/D('17.2'))**2)
 check('witness H self upper C lower',hh.b,cc.a)
 # initial modes
 for d in [30,'28.25']:
    assert D('.95')*D('293.98')*A*R(u)*mode(u,D(d),D(5))>D('.46815' if d==30 else '.49460')
    check('lower hot '+str(d),(D('.95')*D('293.98')*A*R(u)*mode(u,D(d),D(5))).a)
 for d in [27,16]:
    limits['hot negative and residual']=(.604 if d==27 else 1.0,)
    check('hot negative and residual', (D('1.05')*D('294.4')*(A*R(Z)*mode(Z,D(d),D(0))+B(Z,D(d),D(0))*P*Q(D(d))*L*4/pi*E(D('.036')))).b)
 check('cold first', (D('1.05')*D('294.4')*c*mode(Z,D(16),D(0))).b)
 check('witness H1,H2,H3',(D('.95')*D('294.4')*A*R(w)*mode(w,D(30),D(5))).b,(D('.95')*D('293.98')*A*R(u)*mode(u,D(30),D(5))).a,(D('.95')*D('294.4')*A*R(w)*mode(w,D(30),D('3.8'))).b)
 assert D('1.002')*D('293.98')*c*R(u)*mode(u,D('17.2'),D(5))>D('.00176')
 check('witness C1,C2',(D('1.002')*D('293.98')*c*R(u)*mode(u,D('17.2'),D(5))).a,(D('1.05')*D('294.4')*(c*mode(w,D(16),D(0))+B(w,D(16),D(0))*P*Q(D(16))*L*4/pi*E(D('.036')))).b)
 check('witness H3 residual each',(D('.95')*D('294.4')*B(w,D(30),D(0))*P*Q(D(30))*L*4/pi*E(D('.036'))).b)
if __name__=='__main__':heat()


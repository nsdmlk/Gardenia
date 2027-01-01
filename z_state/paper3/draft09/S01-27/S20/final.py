from certificate import *
allgap,fr=upper(chi)
assert allgap<144*D('1e-9') and fr<D('9.825e-9')
# ensure 0.1 nm clearance on any upper exclusion by 52ms
assert D('1.21')*E(-D(15200)*D('.002'))<D('1e-12')
assert K(u)*pp/F*D('1e-12')<D('.35')*D('1e-10')
# moving-layer envelope on a single 10 us pre-probe then idle
v=u-us
assert K(iv('.01650598506','.016539'))<D('.045')
assert D('.045')*pp*10*us*beta(Z)/F*E(D('.41')*D('.001'))<us
assert D(0)<fp(iv('.01650598506','.016539'))<D('.41')
A=D('.9')*Z
V=pp*Q*L
de=(A*(1-v/Z)+pp*Q*Z**2/(8*chi)*(1-(v/Z)**2))/I.cos(sqrt(V*Z**2/(4*chi)))
def ece(on,obs):
 rate=pi**2*chi/Z**2
 d0=A*sqrt(Z/3)*sqrt(1/(2*sqrt(pi)*sig))*E(V*on*us)
 dist=sqrt(3*D('3e8'))*(d0*sqrt((1-E(-2*rate*obs*us))/(2*rate))+de*sqrt(obs*us))
 show('on obs us, D moving',D(on),D(obs),dist)
 assert dist<D('3.28970')
ece(10,1000)
ece(10,20)
for g,t,z in [(0,95,'.0165116'),(10,85,'.0165112'),(990,3,'.01650755'),(990,5,'.01650765')]:
 v=test(z,[(0,10),(g,t)])
 print('program',g,t)
for gap,t,z,i,j in [(0,95,'.0165116','4460.7','4490.2'),(10,85,'.0165112','4024.8','4050.8'),(990,3,'.01650755','537.5','540.0'),(990,5,'.01650765','620.1','621.1')]:
 c,b,c0,h0=test(z,[(0,10),(gap,t)])
 assert c+D('.1')<D(i)<D(j)<b-D('.111')
 assert Uhi+D(j)*D('1e-9')*E(D('.41')*D('.004'))<D(z)
 assert c0<D('29.195') and h0>D('30.16')
 assert D('29.195')+D('.1')+D('1.65')*D('.23')<D('29.677')
 assert D('30.16')-D('.1')-D('1.65')*D('.23')>D('29.677')
assert D('.1')*D('1e-9')*D('.35')>K(u)*pp/F*D('1e-12')
print('CERTIFIED')
# broad geometry upper bound; same geometry in the two adversarial trials
dm=D('.016');dp=D('.030')
P=pp*q/(dm*sqrt(pi));V=P*L;c=D('.08')
rate=pi**2*c/Z**2-V
cosarg=sqrt(V*Z**2/(4*c))
assert rate>0 and cosarg<pi/2
boundary=(A*(1-u/Z)+P*Z**2/(8*c)*(1-(u/Z)**2))/I.cos(cosarg)
Bmax=u/dm/sqrt(pi)
Bmin=u/dp/sqrt(pi)*E(-(u*u/12+D('.005')**2)/dm**2)
b=pm*L*A*Bmax/sqrt(3)
s=Bmin*((pp-pm)*F-pm*L*boundary)-pm*(Z-u)/dm/sqrt(pi)
assert (pp-pm)*F>pm*L*boundary and b>s>0
for j in range(160,300):
 dd=D([j,j+1])/10000
 kk=kb/d*(D('.102')/strip+D('.07')/dd-D('.021')*strip/dd**2)
 assert 0<kk<D('.05')
broad=D('.05')/F*(b-s-s*log(b/s))/rate
show('wide d offset chi: D, b,s, tau_us, length_nm',boundary,b,s,log(b/s)/rate/us,broad*10**9)
assert broad<us
test('.0165075',[(0,10),(990,100,.01)])
c,b,c0,h0=test('.0165075',[(0,10),(990,100,.01)])
assert c+D('.1')<D('454.9')<459<b-D('.111')
assert Uhi+D('459e-9')*E(D('.41')*D('.004'))<D('.0165075')
assert c0<D('29.195') and h0>D('30.16')
print('FINAL PASS')
# During diagnostic integration the hot branch is still above U.
# H is convolution of two exponential densities, so CDF <= nu_s*T.
assert K(u)*pp*10*us*beta(Z)/F*15200*10*us<D('110e-9')
assert D('.05')*pp/F*D('1e-12')<D('.35')*D('1e-10')
assert broad<D('764e-9')
print('EARLY PROBE AND BROAD CLASS PASS')

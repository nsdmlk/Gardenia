"""Outward interval checks for the scalar inequalities used in the analytic proof.
Not a proof checker for the PDE/ODE steps or the time-stepping calculations."""
from ivmodel import *
E=I.exp
U=iv('.01650698516','.01650698517')
assert f(U.a)<0<f(U.b)
strip=U+iv('-.000010','.000010')
kp=kb*(-D('.102')/d/strip**2-D('.021')/d**3)
assert abs(fp(strip))<D('.4') and abs(fp(strip)-f(strip)*kp/K(strip))<1
assert K(strip)>0 and K(strip)<D('.045')
t=D('.00025');pause=D('1e-5')
omega=2*pi/t
def M(l):return E(-l*pause)*(1-E(-l*t))*omega**2/(2*l*(l*l+omega**2))
W=D('.1247')
# A: solve the four linear equalities with interval Gaussian elimination
Z=[D(0),D(1000),D(9000),D(25000)]
A=[[E(-l*t*j)*(M(l)*D(a)/16 if i else 1) for j in range(4)]+[D(b)] for i,(l,a,b) in enumerate(zip(Z,[0,10,5,1],[0,2,3,-5]))]
for j in range(4):
 assert abs(A[j][j])>0
 A[j]=[a/A[j][j] for a in A[j]]
 for i in range(4):
  if i!=j:A[i]=[x-A[i][j]*y for x,y in zip(A[i],A[j])]
v=[a[-1] for a in A]
assert all(abs(z)<abs(v[2]) for z in v[:2]+v[3:])
r0=36/abs(v[2])
assert D('1.4576e-7')<r0<D('1.4577e-7')
print('A amplitude',r0)
print('A signed controls',[str(x*r0) for x in v])
assert D('.020')*pi/2*D(30)/16*2/W<1
assert 8*(E(D('.16'))-1)*D('.020')*5*(pi/2)**2<1
assert 2*(W/(2*d))**2>21
# B: amplitude, shooting, analytic terminal observation
ls,lf=D(15200),D(88400)
s,g=E(-ls*t),E(-lf*t)
alpha=iv('.98','1.02')
def P(z):return (z-s)*(z-g)*(z-alpha)
assert (s+g+alpha)<D('1.05') and s*g+(s+g)*alpha<1 and s*g*alpha<1
assert (1+s)*(1+g)*(1+alpha)<D('2.07')
assert abs(P(1))<D('.021') and (1-s)*(1-g)*D('.02')>D('.019')
tot=D('.000503')
assert (4+D('.021')/2)*t/2<tot
assert (E(4*t+pause)-1)*D('2.07')<D('.0022')
assert (D('3e-6')+D('.045')*D('.05')*tot)*E(D('.4')*(4*t+pause))<D('5e-6')
assert D('.045')*D('.05')*tot*E(D('.4')*(4*t+pause))<D('1.2e-6')
b=U/(d*I.sqrt(pi))*E(-(U/(2*d)*iv(0,1))**2)
gamma=q/U; B=1-E(-1);L=8/E(1)
assert b>D('.4') and b<D('.49') and D(264)<gamma<D(265)
assert L<D('2.944') and B>D('.632') and B<D('.633')
assert D('1.525')/D('.4')<4
assert gamma*D('.49')/D('.4')*tot<D('.164')
assert D('.49')/D('.4')*L/B*D('.164')<D('.94')
assert gamma*B*tot*D('.94')<D('.080')
assert L*8*(E(8*D('.164')*D('.001'))-1)<1
err=2*D('.49')*(L*D('.080')+D('.164')**2/2)
assert err<D('.25')
l=pi**2*D('.1')/U**2;z=E(-l*t)
assert z**9<D('.0003') and abs(P(iv('0','.0003')))<D('.000008')
assert P(z)<D('-.085') and M(l)>D('.000070')
first=2*I.sqrt(2)*D('.4')/pi
assert first>D('.36')
adv=gamma*B*L/D('.49')*(D('.36')**2*D('.000070')*D('.085')-D('.49')**2*t/2*D('.000008'))
assert adv>D('.00077')
print('P(z1)',P(z),'linear minimum',adv,'error factor',err)
print('PASS')

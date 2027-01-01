from certificate import *
R=D('.052')*D('.41')*(Z-u)
eps=(Z/u-u/Z)/2
A=D('.9')*Z
for j in range(1600,3000):
 dd=D([j,j+1])/100000
 kk=kb/d*(D('.102')/strip+D('.07')/dd-D('.021')*strip/dd**2)
 assert kk<D('.0464') and kk*E(-(D('.005')/dd)**2)>D('.0396')
assert D('1.21')*E(-15200*D('.002'))<D('1e-12')
assert D('.0464')*pp/F*D('1e-12')<D('.35e-10')
for dm,k1,k2 in [(D('.016'),D('.0396'),D('.0464')),(d,D('.0447'),D('.0448'))]:
 B=u/dm/sqrt(pi);beta0=E(-u*u/(12*dm**2))
 P=(30*us+R)/(k1*D('1.01')*beta0*(1-D('1e-12')))
 Y=D('1.01')*q/u*P
 err=eps*Y+(A+Y)/u*(30*us+2*R)
 v=D('.99')*L*q/u
 b=D('.99')*(Z/u)*L*(A/2+err)
 s=D('.02')*F*beta0-D('.99')*(Z-u)/u
 assert b>s>0
 bound=k2/F*(b*(E(v*P)-1)/v-s*P)+D('1e-10')
 show('dm P err b s bound_nm',dm,P,err,b,s,bound*10**9)
 assert bound<(1511 if dm<d else 1137)*D('1e-9')
 for c,r,t in [('.1','1','.25'),('.1','.5','.125'),('.1','.25','.25'),('.1','.1','.25'),('.4','.25','.25')]:
  x=1-D(t)
  lam=8*D(c)/Z**2/(x*x+(1-x*x)/D(r))
  rate=lam-v*p0*B
  S=s-D('.99')*Z/u*L*err*E(v*P)
  C=D('.99')*Z/u*L*A/sqrt(3)
  assert C>S>0
  if rate>0:
   spec=k2*p0*B/F*(C-S-S*log(C/S))/rate+D('1e-10')
   show('core ratio thickness rate spectral_nm',D(c),D(r),D(t),rate,spec*10**9)
  else:print('inconclusive',c,r,t)
dist=(A+pp*Q*10*us)*sqrt(9*10**8*20*us)
show('D20',dist)
assert dist<D('2.36')

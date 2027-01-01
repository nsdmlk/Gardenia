from certificate import *
R=D('.052')*D('.41')*(Z-u)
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
 err=(Z-u)/u*Y+(A+Y)/u*(30*us+2*R)
 v=D('.99')*L*q/u
 b=D('.99')*L*(A*Z/u/2+err)
 s=D('.02')*F*beta0-D('.99')*(Z-u)/u*F
 assert b>s>0
 bound=k2/F*(b*(E(v*P)-1)/v-s*P)+D('1e-10')
 show('dm P err b s bound_nm',dm,P,err,b,s,bound*10**9)
 assert bound<(1467 if dm<d else 1100)*D('1e-9')

from model import *
from functools import lru_cache
E=I.exp; sqrt=I.sqrt; log=I.ln
u=D('.01650698506'); Uhi=u+D('1.1e-10'); Z=D('.016539')
us=D('1e-6'); p0=D('1.98'); pm=p0*D('.99'); pp=p0*D('1.01')
Q=q/d/sqrt(pi); F=1-E(-D(1)); L=D('2.944')
assert 8/E(D(1))<L
strip=iv('.01650698506','.016539')
assert f(u+D('1e-10'))<0<f(Uhi) and D('.35')<fp(strip)<D('.41')
assert D('.0447')<K(strip)<D('.0448')
assert Uhi+30*us*E(D('.41')*D('.052'))<Z
def show(title,*args):
 print(title,*[format(float(v.mid),'.11g') for v in args])
def beta(w):
 y=w/(2*d)
 return 2*y/sqrt(pi)*sum((-y*y)**j/(factorial(j)*(2*j+1)) for j in range(14))+iv('-1e-18','1e-18')
assert (Z/(2*d))**28/factorial(14)<D('1e-18')
def edge(w):
 return w/d/sqrt(pi)*E(-(w/(2*d))**2)
def square(w):
 y=w/(2*d)
 return (2*y)**2/pi*sum((-2*y*y)**j/(factorial(j)*(2*j+1)) for j in range(18))+iv('-1e-18','1e-18')
assert (2*(Z/(2*d))**2)**18/factorial(18)<D('1e-18')
def upper(c):
 V=pp*Q*L; lam=pi**2*c/Z**2-V
 A=D('.9')*Z
 D0=(A*(1-u/Z)+pp*Q*Z**2/(8*c)*(1-(u/Z)**2))/I.cos(sqrt(V*Z**2/(4*c)))
 assert lam>0 and V*Z**2/c<pi**2
 # initial tent on inner slab plus D0 cos-profile barrier
 b=pm*L*A*sqrt(square(u)/3)
 s=(pp-pm)*beta(u)*F-pm*(beta(Z)-beta(u)+L*D0*beta(u))
 assert b>s>0
 cutoff=log(b/s)/lam
 val=K(u)/F*(b-s-s*log(b/s))/lam
 T=10*us; front=K(u)/F*(b*(1-E(-lam*T))/lam-s*T)
 show('chi,edge,b,s,cutoff_us,all_nm,front_nm',c,D0,b,s,cutoff/us,val*10**9,front*10**9)
 assert cutoff<1000*us and val<208*D('1e-9')
 return val,front
for c in [D('.08'),chi,D('.4')]:upper(c)
# white radiometry, fixed layer, unforced and driven
sig=D('.015')/sqrt(8*log(D(2)))
for p in [D(0),pp]:
 rate=pi**2*chi/Z**2-L*p*Q
 dist=D('.9')*Z*sqrt(Z/3)*sqrt(1/(2*sqrt(pi)*sig))*sqrt(3*D('3e8')/(2*rate))
 show('p,rate,d',p,rate,dist)
 assert dist<D('3.28970')
# lower free speed below U. Covers launch at U-0.1 nm
assert fp(iv('.0164','.016507'))>D('.35')
wait=log((Uhi-D('.0164'))/D('1e-10'))/D('.35')
for i in range(1010,16401,10):
 wait+=10*us/(-f(i*us))
show('suppression time upper s plus 4ms',wait)
assert wait<D('59.9')
@lru_cache(None)
def harmonics(wstr):
 w=D(wstr); y=w/(2*d); c=w/(d*sqrt(pi))
 # integrate against cos by composite midpoint rule, absolute 2nd derivative bound
 M=512
 x=[(i+D('.5'))/M for i in range(M)]
 weights=[c*E(-(y*r)**2) for r in x]
 ret=[]
 for j in range(18):
  k=pi*(j+D('.5'))
  err=(1+2*k+k*k)/(24*M*M)
  B=sum(v*I.cos(k*r) for v,r in zip(weights,x))/M+iv(-1,1)*err
  ret.append((k,B,4*chi*k*k/w**2))
 return ret
def calc(zstr,hot,program,cosine=False):
 wstr='.01650698506' if hot else zstr
 w=D(wstr); z=D(zstr);p=pm if hot else pp
 total=sum(part[1]*(D(str(part[2])) if len(part)>2 else 1) for part in program)*us
 theta=(D('.9')*z+F/L)*E(pp*Q*L*total)-F/L
 slope=(E(-D(1))-E(-E(8*theta)))/theta if hot else L
 g=p*q/w*slope*(edge(w) if hot else w/d/sqrt(pi))
 H=harmonics(wstr)
 vals=[]
 for j,(k,B,lam) in enumerate(H):
  if hot and not cosine: vals.append(D('1.799')*w/k**2*E(-lam*10*us))
  else: vals.append(D('.009' if hot else '.00002') if j==0 else D(0))
 avg=[]
 for part in program:
  gap,length=part[:2]; scale=D(str(part[2])) if len(part)>2 else D(1)
  t=length*us; S=D(0)
  for j,(k,B,lam) in enumerate(H):
   v=vals[j]*E(-gap*us*lam)
   l=lam-g*scale
   assert l>0
   r=E(-l*t); R=(1-r)/(l*t)
   src=2*scale*p*q/w*F*B/l
   S+=B*(v*R+src*(1-R))
   vals[j]=v*r+src*(1-r)
  # initial hot tent tail in L2; all omitted source contributions are nonnegative
  if hot:
   assert E(-4*chi*(18*pi)**2/w**2*10*us)<D('1e-19')
   S-=D('1e-18')
  else:
   # B_n <= w/(d sqrt(pi) k_n). Integral test on half-integer grid.
   diff=4*chi/w**2-g/(18*pi)**2
   assert diff>0
   S+=2*p*q/w*F*(w/d)**2/pi/diff/(pi**4*3*D('17.5')**3)
  avg.append(beta(w)*F+slope*S)
 return avg
def test(z,prog,cosine=False):
 cold=calc(z,False,prog,cosine); hot=calc(z,True,prog,cosine)
 age=sum(part[0]+part[1] for part in prog)*us
 assert age<D('.002')
 def area(v):return sum(b*part[1]*us*(D(str(part[2])) if len(part)>2 else 1) for b,part in zip(v,prog))
 C=K(u)*pp*area(cold)/F
 a=D('.41')
 lap=15200*D(88400)/((15200+a)*(88400+a))
 assert D('1.21')*E(-15200*D('.001'))<D('0.000001')
 H=K(D(z))*pm*area(hot)/F*E(-a*age)*(lap-D('.000001'))
 show('C,H,gap nm and cold/hot first reading pp',C*10**9,H*10**9,(H-C)*10**9,cold[0]*100,hot[0]*100)
 return C*10**9,H*10**9,cold[0]*100,hot[0]*100
if __name__=='__main__':
 for gap in [0,10,990]:
  for length in ([1,3,5,10] if gap>100 else [55,70,85,100,120,130]):
   z='.016508' if gap>100 else '.016514'
   print(gap,length,end=' ')
   test(z,[(0,10),(gap,length)])


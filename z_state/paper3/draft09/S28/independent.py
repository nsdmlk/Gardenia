"""Separate local calculation using mpmath quadrature, and S24-A by
analytic heat integrals with a fourth-order Runge-Kutta width solver.
No import of prep, sim or test28. SI and full island width."""
import mpmath as mp
import math,numpy as np,csv
mp.mp.dps=46
a=mp.mpf
p=mp.pi;d=a('.01904');rs=a('1.9')/mp.sqrt(6)
c=rs**2/a('1021.7582426484306');q=a('4.365363490834583')
def f(x):
 return c*(-3/rs-x/(a('2.44')*a('1.9')**2)+mp.sqrt(rs/a('6.2'))/2*(
  1/(x+rs**2/(10000*x))+1/(x+28*rs**2/(2500*x))-(a('.015')*rs)**2/x**3))
def K(x):
 r=x/d
 g=a('.3')*r if r<2 else mp.exp(-1/r)
 return c*16/p*(4*p*a('1e-7'))*p**a('1.5')*d*110200/(a('5.51')*rs/a('9.3')*x*x)*(a('.07')*r**2*(1-g)+a('.34')*g)
U=mp.findroot(f,(a('.016'),a('.017')))
B=1-mp.exp(-1);W=a('.1247')
def moment(y):
 return (1+y)**a('1.5')-1
def diff(fn):
 return fn(1)-fn(-1)
def coefficients(w,amp):
 chi=a('.1') if w==U else w*w/(a('.001')*p**2)
 def u(x,s):
  v=mp.cos(p*x/2)
  return amp*v*(1+s*a('.016')*(1-v*v)*(5*v*v-2))
 def Q(g):return mp.quad(g,[0,.5,1])
 A={s:Q(lambda x:w/(mp.sqrt(p)*d)*mp.exp(-(w*x/(2*d))**2)*(1-mp.exp(-mp.exp(8*u(x,s))))) for s in (1,-1)}
 m={s:Q(lambda x:moment(u(x,s))) for s in (1,-1)}
 n={s:Q(lambda x:(1-2*x)*moment(u(x,s))) for s in (1,-1)}
 xi=a('.001');z=xi/1.5;f0=f(w) if w!=U else a(0)
 C=-K(w)*15200*88400/(6*B)
 md=4*chi/w**2*(amp*a('.002')*16*p)+q/w*(A[1]-A[-1])
 print('W, f, K',*[mp.nstr(v,14) for v in (w,f0,K(w))])
 print('delta A, m, n, derivative of mean',*[mp.nstr(v,14) for v in (A[1]-A[-1],m[1]-m[-1],n[1]-n[-1],md)])
 assert A[1]>A[-1] and m[1]>m[-1] and n[1]>n[-1] and md>0
 for tag,r,z0,g in [('base',0,0,m),('lin',0,z,m),('res',1,0,m),('ohm',0,z,m),('both',1,z,m),('hel',0,z,n),('mixed',1,z,n)]:
  if tag=='lin':k=2;coef=-xi*md/2
  elif tag=='base' or (tag=='res' and w==U):
   k=3;coef=C*diff(lambda s:A[s]/(1+r*m[s]))
  else:k=1;coef=diff(lambda s:(f0-z0*g[s])/(1+r*m[s]))
  yield dict(W_m=float(w),case=tag,order=k,coeff_SI=float(coef),coeff_nm_per_us_k=float(coef*10**(9-6*k)))
def free(x):
 r=1.9/math.sqrt(6)
 return r*r/1021.7582426484306*(-3/r-x/(2.44*1.9**2)+math.sqrt(r/6.2)/2*(
  1/(x+r*r/(1e4*x))+1/(x+28*r*r/(2500*x))-(.015*r)**2/x**3))
def replay():
 # Solve the four moment constraints separately at high precision.
 h=a('.00025');ww=2*p/h;dec=[1000,9000,25000];u=[10,5,1]
 T=mp.matrix(4)
 for i in range(4):
  T[0,i]=1
  for j,k in enumerate(dec):
   T[j+1,i]=mp.mpf(u[j])/16*mp.quad(lambda s:mp.sin(p*s/h)**2*mp.exp(-k*(i*h+h-s+a('.00001'))),[0,h])
 y=mp.lu_solve(T,mp.matrix([0,2,3,-5]));v=np.array([float(36*g/max(map(abs,y))) for g in y])[::-1]
 print('four coefficients',v)
 x,w=np.polynomial.legendre.leggauss(88);x=.5*(x+1);w=w/2
 mat=np.cos(np.outer([1,3,5],x)*np.pi/2)
 # convolution of sin² with exp, finite pulse, via complex primitives
 t=np.arange(2021)*.5e-6;lam=np.array(dec)[:,None]
 M=np.zeros((2,3,len(t)))
 for i,r in enumerate(v):
  t1=t-.00025*i;v1=np.clip(t1,0,.00025)
  F=.5*((-np.expm1(-lam*v1))/lam-((np.exp(1j*float(ww)*v1)-np.exp(-lam*v1))/(lam+1j*float(ww))).real)
  M+=np.array([40+r,40-r])[:,None,None]*np.array(u)[None,:,None]/16*F*np.exp(-lam*np.maximum(t1-v1,0))
 Y=M.transpose(0,2,1)@mat;mean=Y@w;N=((1+Y)**1.5-1)@w;H=((1+Y)**1.5-1)@(w*(1-2*x))
 assert abs(mean[0,-1]-mean[1,-1])<1e-14
 print('terminal contrast m,n',N[0,-1]-N[1,-1],H[0,-1]-H[1,-1])
 def rk(z,h,F,i):
  k1=h*F(z,i);k2=h*F(z+k1/2,i+1);k3=h*F(z+k2/2,i+1);k4=h*F(z+k3,i+2)
  return z+(k1+2*k2+2*k3+k4)/6
 start=0.
 for i in range(1010):start=rk(start,-1e-6,lambda z,i:free(.1247+z*1e-9)*1e9,i)
 tables=list(csv.DictReader(open('preparation.csv')))
 for tag,r,X in [('base',0,N*0),('res',1,N*0),('lin',0,1.5*mean),('ohm',0,N),('both',1,N),('hel',0,H),('mixed',1,H)]:
  def rhs(z,i):return (free(.1247+z*1e-9)-(.001/1.5)*X[:,i])/(1+r*N[:,i])*1e9
  z=np.ones(2)*start;ds=[]
  for j in range(0,2020,2):
   z=rk(z,1.e-6,rhs,j)
   ds.append(z[0]-z[1])
  ref=next(t for t in tables if t['case']==tag and t['ng']=='96')
  err=max(abs(ds[-1]-float(ref['end_nm'])),abs(max(map(abs,ds))-float(ref['peak_sample_nm'])))
  print('RK4',tag,max(map(abs,ds)),ds[-1],err)
  assert err<5e-9
def main():
 rows=list(coefficients(W,a('.05')))+list(coefficients(U,a('.009')))
 with open('local.csv','w',newline='') as out:
  wr=csv.DictWriter(out,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
 step=list(csv.DictReader(open('step.csv')))
 for rec in rows:
  def v(k,n,t):
   return next(float(r['gap_nm']) for r in step if r['case']==rec['case'] and r['kind']==k and int(r['n'])==n and abs(float(r['t_us'])-t)<1e-9 and abs(float(r['W_m'])-rec['W_m'])<1e-12)
  dt=.001 if rec['order']==1 else .01
  left=v('SP',96,dt);right=v('SP',96,2*dt)
  pp=math.log(abs(right/left),2)
  ratio=left/(rec['coeff_nm_per_us_k']*dt**rec['order'])
  last=[v(k,n,1000) for k,n in [('SP',48),('SP',96),('FV',128),('FV',256)]]
  print(rec['case'],'coef',rec['coeff_nm_per_us_k'],'power',pp,'ratio',ratio,'gap 1ms',last)
  assert abs(pp-rec['order'])<.03 and abs(ratio-1)<.03
  assert abs(last[0]-last[1])<2e-5 and abs(last[3]-last[1])<.003
 replay()
 print('PASS')
if __name__=='__main__':main()

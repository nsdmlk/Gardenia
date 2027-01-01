from sim import *
from scipy.integrate import quad
F=lambda x:-np.expm1(-np.exp(8*x))
def program(R):
 if R==0:return [(10,1,1),(10,0,0),(120,1,1)]
 a=abs(R); amp=min(1,130/a) if R>0 else 1
 return [(a,0,amp),(max(0,130-a),amp,amp),(a,amp,0)]
def trial(n,fv,R,off,hot,scale,core=.1):
 w0=U+off*1e-9
 m=3*n//4
 v=np.minimum(np.arange(n+1)/m,1)
 h=U/4
 def grid(w):return (w-h)*v+h*np.maximum(0,np.arange(n+1)-m)/(n-m)
 chi=core*np.where(np.arange(n)<m,1,.25)
 X=grid(w0)
 x=((X[1:]+X[:-1])/2 if fv else X[:-1])/w0
 a=pi*(np.arange(32)+.5)
 init=np.cos(np.outer(x,a))@(1.799*w0/a**2*np.exp(-4*.1*a*a*1e-5/w0**2)) if hot else .00002*np.cos(pi*x/2)
 z=np.r_[init*np.diff(X)*n/U if fv else init,0.,0.,off,0.]
 for stage,(dt,p0,p1) in enumerate(program(R)+[(3000,0,0)]):
  if not dt:continue
  def rhs(t,y):
   j,l,o,s=y[-4:];w=U+o*1e-9
   speed=f(w)-k(w)*l
   if stage==3:return np.array([-15200*j,88400*(j-l),speed*1e9,0.])
   power=1.98*scale*(p0+(p1-p0)*t*1e6/dt)
   X=grid(w);dx=np.diff(X)
   if fv:
    temp=y[:-4]*U/n/dx
    source=np.exp(-((X[:-1]+X[1:])/(4*d))**2)*F(temp)/(d*np.sqrt(pi))
    absor=source@dx
    res=dx/chi
    flux=8*np.r_[0,np.diff(temp)/(res[1:]+res[:-1]),-temp[-1]/res[-1]]
    flux[1:-1]+=speed*v[1:-1]*(temp[:-1]+temp[1:])/2
    dr=(np.diff(flux)+power*q*source*dx)*n/U
   else:
    temp=np.r_[y[:-4],0.]
    source=np.exp(-(X/(2*d))**2)*F(temp)/(d*np.sqrt(pi))
    absor=(source[:-1]+source[1:])@dx/2
    slope=np.diff(temp)/dx
    dr=8*np.diff(np.r_[0,chi*slope])/(dx+np.r_[0,dx[:-1]])
    dr+=power*q*source[:-1]+speed*v[:-1]*(slope+np.r_[0,slope[:-1]])/2
   return np.r_[dr,15200*(power*absor/F(0)-j),88400*(j-l),speed*1e9,absor*power*1e6/1.98/scale if stage==0 else 0.]
  sol=solve_ivp(rhs,(0,dt*1e-6),z if stage!=3 else z[-4:],method='BDF' if fv else 'Radau',rtol=3e-9,atol=np.r_[np.full(0 if stage==3 else n,2e-12),1e-12,1e-12,1e-7,1e-10])
  assert sol.success
  z=sol.y[:,-1]
 t,a,b=program(R)[0]
 return z[-2],200*z[-1]/(t*(a+b))
def root(n,fv,R,hot,core):
 x=43*max(130,-R)
 for i in range(8):
  r,s=trial(n,fv,R,x,hot,1.01-.02*hot,core)
  if abs(r)<.0001:return x,s
  x-=r
 raise ValueError(r)
def delay(n,fv,R,hot,core):
 o,s=trial(n,fv,R,3000,hot,1,core)
 assert o<0
 return quad(lambda y:-1/f(y),.001,U+o*1e-9,epsrel=1e-10)[0]+(3000+sum(z[0] for z in program(R)))*1e-6,s
if __name__=='__main__':
 with open('data.csv','w') as out:
  wr=csv.writer(out)
  wr.writerow('core R_us method N cold_nm hot_nm gap_nm cold_pp hot_pp tc_s th_s delay_ms cold_at3_pp hot_at3_pp'.split())
  for core in [.1,.4]:
   for R in [0,100,300,1000,-300,-1000]:
    for fv,n in ([(1,48),(0,48),(0,96),(1,96),(1,192)] if core==.1 and R>=0 else [(1,96)]):
     c,a=root(n,fv,R,False,core);b,e=root(n,fv,R,True,core)
     tc,sc=delay(n,fv,R,False,core);th,sh=delay(n,fv,R,True,core)
     wr.writerow([core,R,'FV' if fv else 'FD',n,c,b,b-c,a,e,tc,th,(tc-th)*1000,sc,sh]);out.flush()

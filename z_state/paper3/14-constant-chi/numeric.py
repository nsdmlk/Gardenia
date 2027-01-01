"""Independent cell-centred moving-domain method of lines. Numerical only."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
pi=np.pi
s=1.9/np.sqrt(6); h=s*s/1021.7582426484306
a=(s/100)**2;b=28*(s/50)**2
C=h*16/pi*4*pi*1e-7*pi**1.5*110200/(s*5.51/(1.5*6.2))
F0=1-np.exp(-1)
def free(w):
    return h*(-3/s-w/(2.44*1.9**2)+np.sqrt(s/6.2)/2*(w/(w*w+a)+w/(w*w+b)-(.015*s)**2/w**3))
U=brentq(free,.016,.017,xtol=1e-15)
def trial(n,chi,A,extra=False):
    x=(np.arange(n)+.5)/n
    d=.030;off=.005
    y=np.r_[A*np.cos(pi*x/2),U+3e-6,0.,0.,0.]
    def rhs(t,y):
        w,j1,j2,total=y[-4:]
        theta=y[:-4]
        k=C*(.102/w+.07/d-.021*w/d**2)
        dw=free(w)-k*np.exp(-(off/d)**2)*j2
        z=np.r_[theta[0],theta,-theta[-1]]
        g=(np.exp(-((x*w/2-off)/d)**2)+np.exp(-((x*w/2+off)/d)**2))/2
        src=g*(-np.expm1(-np.exp(8*theta)))/(d*np.sqrt(pi))
        absorb=w*np.mean(src)
        temp=4*chi*(n/w)**2*(z[2:]-2*theta+z[:-2])+x*dw/w*(z[2:]-z[:-2])*n/2+p*4.365363490834583*src
        return np.r_[temp,dw,88400*(p*absorb/F0-j1),15200*(j1-j2),100*.95*absorb/1e-5 if p else 0.]
    ts=[0,.0014,.006,.048] if extra else [0,.0014,.048]
    out=[]
    for i,t in enumerate(ts):
        for p,dt in [(.095,1e-5),(0.,ts[i+1]-t-1e-5 if i<len(ts)-1 else 0.)]:
            if dt<=0:continue
            y[-1]=0.
            sol=solve_ivp(rhs,(0,dt),y,method='BDF',atol=1e-12,rtol=2e-9)
            assert sol.success
            y=sol.y[:,-1].copy()
            if p: out.append(y[-1])
    r=ts[-2]/ts[-1]
    return (1-r)*out[0]-out[-2]+r*out[-1]
if __name__=='__main__':
 for n in [32,64,128]:
    for chi in [.0004,.01,.05,.1,.4]:
        H=trial(n,chi,.009);B=trial(n,chi,.00002)
        print(n,chi,*[round(x,10) for x in [H,B,(H-B)/4]],flush=True)
    cold=trial(n,.1,.00002)
    root=brentq(lambda c:trial(n,c,.009)-cold,.0004,.01,xtol=1e-11)
    print('hot root vs cold .1, fourth-probe contrasts',n,root,trial(n,root,.009,True),trial(n,.1,.00002,True),flush=True)

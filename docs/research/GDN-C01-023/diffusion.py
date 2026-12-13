import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import least_squares
from scipy.integrate import cumulative_trapezoid
from pathlib import Path
import json
t,obs,_=np.loadtxt('../GDN-C01-020/inputs.csv',delimiter=',',skiprows=1).T
ip=110000.;a=.25;B=1.44;R=.88;kap=1.32;mu=4e-7*np.pi
Kc=2*np.pi*a*a*B/(mu*R*ip);K=Kc*(1+kap**2)/2
def equilibrium(par,p,T,bs,w,N,ts,save=False):
 alpha,d=par
 y=np.linspace(0,1,N+1);h=1/N;v=y[1:-1];m=(y[1:]+y[:-1])/2
 k=K*(1+d*y**p)
 Te=50+(T-50)*(1-m)**alpha
 eta=5.2e-5*1.5*17/Te**1.5
 def norm(x):return x/x.sum()
 oh=norm(1/eta);ec=norm(np.exp(-m/w**2));boot=norm(m*(1-m))
 f=.96*40000/ip
 def total(g):return np.r_[0,np.cumsum((1-bs-g)*oh+g*ec+bs*boot)]
 steady=total(f);initial=total(0)
 D=4*v*k[1:-1]/(mu*a*a*Kc*kap**2*h**2)
 L,U=eigh_tridiagonal(-D*(eta[:-1]+eta[1:]),np.sqrt(D[:-1]*D[1:])*eta[1:-1])
 assert L.max()<0
 coef=U.T@((initial-steady)[1:-1]/np.sqrt(D))
 F=np.tile(steady,(len(ts),1))
 F[:,1:-1]+=(np.exp(np.outer(ts-.4,L))*coef)@U.T*np.sqrt(D)
 q=k*y/np.maximum(F,1e-14);q[:,0]=2*q[:,1]-q[:,2]
 psi=cumulative_trapezoid(1/q,y,axis=1,initial=0)
 q95=np.array([np.interp(.95*z[-1],z,Q) for z,Q in zip(psi,q)])
 rho=[];s=[]
 for Q in q:
  idx=np.where((Q[:-1]<2)&(Q[1:]>=2))[0]
  assert len(idx)==1
  i=idx[0];u=y[i]+h*(2-Q[i])/(Q[i+1]-Q[i])
  rho.append(u**.5);s.append(u*np.interp(u,y,np.gradient(Q,h)))
 j=np.diff(F,axis=1)/h
 E=eta*(j-(f*ec+bs*boot)/h)*ip/(np.pi*a*a*kap)
 assert abs(j.mean(axis=1)-1).max()<1e-10
 if save:
  assert j.min()>0
  actual=np.array([np.interp(o**2,y,g) for o,g in zip(obs,F)])
  required=K*(1+d*obs**(2*p))*obs**2/2
  print('enclosed excess kA at end',round(float((actual-required)[-1]*ip/1000),3))
  np.savetxt(save+'.csv',np.c_[m**.5,Te,eta,j[0]*ip/(np.pi*a*a*kap),j[-1]*ip/(np.pi*a*a*kap),E[0],E[-1]],delimiter=',',header='rho,Te_eV,eta_ohm_m,j0_A_m2,j1_A_m2,E0_V_m,E1_V_m',comments='')
 return np.array([rho,s,q95,q[:,0],2*np.pi*R*E[:,-1]])
results={};params={}
for name,p,T,bs,w in [('prior',2,1000,0,.1),('p2',2,1000,0,.1),('p4',4,1000,0,.1),('cold',2,500,0,.1),('hot',2,2000,0,.1),('bootstrap',2,1000,.1,.1),('wide',2,1000,0,.25)]:
 def residual(x):
  r,_,q,_,_=equilibrium(x,p,T,bs,w,480,t[:1])
  return [(r[0]-obs[0])*10,q[0]-7]
 x=[1.5,0] if name=='prior' else least_squares(residual,[1.5,.7],bounds=([.2,0],[6,2])).x.tolist()
 params[name]=[x,p,T,bs,w]
 v=equilibrium(x,p,T,bs,w,960,t,name)
 e=abs(v-equilibrium(x,p,T,bs,w,480,t)).max(axis=1)
 results[name]=v
 print(name,np.round(x,4),np.round(v[:4,[0,-1]].T,4),np.round(e[:3],5),'rms',np.mean((v[0]-obs)**2)**.5)
np.savez('equilibria.npz',t=t,obs=obs,**results)
Path('params.json').write_text(json.dumps(params,indent=2))

import numpy as np
from math import e
B=1-1/e
L=8/e
laws=['G8','constant','linear','exp','sat','G4','G12','reverse','quad']
def pair(name):
 if name.startswith('G'):
  a=float(name[1:])
  return lambda x:-np.expm1(-np.exp(a*x)),lambda x:a*np.exp(a*x-np.exp(a*x))
 if name=='linear':return lambda x:np.minimum(1.,B+L*x),lambda x:L*(B+L*x<1.)
 if name=='exp':return lambda x:np.minimum(1.,B*np.exp(L/B*x)),lambda x:L*np.exp(L/B*x)*(B*np.exp(L/B*x)<1.)
 if name=='sat':return lambda x:1-np.exp(-8*x)/e,lambda x:L*np.exp(-8*x)
 if name=='reverse':return lambda x:np.maximum(0.,B-L*x),lambda x:-L*(B-L*x>0.)
 if name=='quad':return lambda x:1-np.exp(-64*x*x)/e,lambda x:128*x*np.exp(-64*x*x)/e
 assert name=='constant'
 return lambda x:B+0*x,lambda x:0*x
class Law:
 def __init__(self,name):
  self.f,self.df=pair(name)
  self.max=0.
 def __call__(self,x):
  self.max=max(self.max,float(np.max(x)))
  return self.f(x)


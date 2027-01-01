from search import *
from scipy.optimize import brentq
for z in (1,2,3):
 for L in (1,32,74,140):
  def fun(e):
   a=get([(1.9*(1-e),L,.1,2,z),(1.9*(1+e),L,.1,2,0)],96,.4)
   return a[0,0]-a[1,0]
  print(z,L,brentq(fun,0,.15)*100)

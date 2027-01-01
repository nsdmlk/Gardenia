"""Independent moving-domain finite-volume and nodal integrations."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import roots_legendre
from functools import lru_cache
import csv
pi=np.pi;r=1.9/np.sqrt(6);d=.01904;chi=.1;q=4.365363490834583
coef=r*r/1021.7582426484306
def f(w):
 return coef*(-3/r-w/(2.44*1.9**2)+.5*np.sqrt(r/6.2)*(w/(w*w+(.01*r)**2)+w/(w*w+28*(.02*r)**2)-(.015*r)**2/w**3))
def k(w):
 z=w/d
 return coef*16/pi*4*pi*1e-7*pi**1.5*d*110200/(r*5.51/9.3)*(.07*z*z+(.34-.07*z*z)*.3*z)/w**2
U=brentq(f,.016,.017,xtol=1e-17)

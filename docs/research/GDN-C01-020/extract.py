import numpy as np,pymupdf as pdf,sys
d=pdf.open(sys.argv[1])
def curve(page,index):
 a=d[page-1].get_drawings()[index]['items']
 return np.array([tuple(j[1]) for j in a]+[tuple(a[-1][2])]).T
t=np.round(np.arange(.5925,.7976,.001),5)
x,y=curve(17,113)
rho=np.interp(t,(x-109.456)*2.5/104.768,(328.110-y)/52.384)
x,y=curve(20,42)
b=np.interp(t,.5+(x-202.88)/98.365,226.786835-y)
np.savetxt('inputs.csv',np.c_[t,rho,b/b[0]],delimiter=',',header='t_s,rho2,beta_relative',comments='')

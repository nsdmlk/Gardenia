import pymupdf as pdf,numpy as np,sys
d=pdf.open(sys.argv[1])
r=np.linspace(0,1,1001)
a=[r]
for i in [3681,3682]:
 lines=d[4].get_drawings()[i]['items']
 x,y=np.array([tuple(l[1]) for l in lines]+[tuple(lines[-1][2])]).T
 a.append(np.interp(r,.8*(x-237.673)/(484.212-237.673),np.maximum(0,417.3721-y),right=0)/((417.3721-233.4)/30))
np.savetxt('power.csv',np.array(a).T,delimiter=',',header='rho,L4_per_m3,L6_per_m3',comments='')

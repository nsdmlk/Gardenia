import pymupdf as pdf,numpy as np,sys
d=pdf.open(sys.argv[1]);b=d[4].get_drawings()
a=np.array([[tuple(j['items'][0][k]) for k in (1,2)] for j in b[2392:2981]])
loops=np.split(a,np.where(np.linalg.norm(a[:-1,1]-a[1:,0],axis=1)>.05)[0]+1)
assert len(loops)==10
np.savetxt('loops.csv',np.vstack([np.c_[np.full(len(v),i),v[:,0]] for i,v in enumerate(loops)]),delimiter=',',header='id,x,y',comments='')

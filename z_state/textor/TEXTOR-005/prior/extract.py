import numpy as np, pymupdf as fitz, hashlib, io
from PIL import Image
from pathlib import Path
from urllib.request import urlretrieve
def pdf(name,url,h):
 if not Path(name).exists(): urlretrieve(url,name)
 assert hashlib.sha256(Path(name).read_bytes()).hexdigest().upper()==h
 return fitz.open(name)
e=pdf('eps.pdf','https://info.fusion.ciemat.es/OCS/EPS2006/pdf/P2_169.pdf','9A64D0B77EB21B5C118D932C3F24781469C1F77BFFB2E21D9989AE538E618F58')
d=pdf('thesis.pdf','https://pure.tue.nl/ws/files/2477693/200710705.pdf','A4F4A627B1F72616CCA876E1E498A3573C999D256A62DEED116DD9967009C80B')
open('fig.png','wb').write(d.extract_image(646)['image'])
def masks(doc,i):
 r,g,b=np.array(Image.open(io.BytesIO(doc.extract_image(i)['image'])).convert('RGB')).transpose(2,0,1)
 return (r>150)&(g<90)&(b<90),(r<90)&(g<90)&(b<90),(r>150)&(g<100)&(b>150)
for i,x0,scale,y0,unit,name in [(18,293,3.0,606,1825,"before"),(22,294,2.96,611,3800,"width_on"),(20,124,3.61,591,1785,'peak'),(23,148,3.45,593,3750,'width')]:
 a=masks(e,i)[0]
 rows=[((x-x0)/scale,(y0-np.median(np.where(a[:,x])[0]))/unit,x) for x in np.where(a.any(axis=0))[0]]
 np.savetxt(name+'.csv',rows,delimiter=',',header='ms_from_switch,value_SI_or_fraction,pixel',comments='')
for a,p,lo,base in zip(masks(d,653),[400,300,200],[24,103,175],[93,171,229]):
 rows=[]
 for x in range(103,320):
  y=np.where(a[:,x])[0]; y=y[(y>=lo)&(y<base-1)]
  if len(y):
   y=y[y<=y.min()+5]
   rows.append(((x-98)/233,(base-np.median(y))/(323-base+259),x,np.median(y)))
 np.savetxt(str(p)+'.csv',rows,delimiter=',',header='(Omega+1)/2,theta,x,y',comments='')





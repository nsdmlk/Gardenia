from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit
from reportlab.lib.colors import HexColor
from pathlib import Path
import re
for k,s in [('R',''),('B','-Bold')]:
 pdfmetrics.registerFont(TTFont(k,'/usr/share/fonts/truetype/dejavu/DejaVuSans'+s+'.ttf'))
w,h=A4;c=Canvas('Gardenia_Paper3_Study20_RU.pdf',pagesize=A4)
c.setTitle('Gardenia • Одна пара профилей и наблюдаемость')
teal='#00746D';navy='#19354E'
def put(x,y,f,n,t,col=navy):
 c.setFillColor(HexColor(col)); c.setFont(f,n); c.drawString(x,y,t)
def chart(y):
 import csv
 rows=list(csv.DictReader(open('numeric.csv')))
 for panel,(x,label) in enumerate([(66,'Пауза после пробы, мкс'),(330,'Смещение от оси, мм')]):
  put(x,y,'B',8,('Расстояние корней, нм' if panel==0 else 'Смещения корней от U, нм'))
  lo,hi,xt=(20,40,[50,100,150,200]) if panel==0 else (3500,4100,[0,1,2,5])
  X=lambda val:x+195*(val-(0 if panel else 40))/(5 if panel else 160)
  Y=lambda val:y-97+77*(val-lo)/(hi-lo)
  for v in [lo,(lo+hi)/2,hi]:
   c.setStrokeColor(HexColor('#d1dcdf'));c.line(x,Y(v),x+195,Y(v));put(x-24,Y(v)-2,'R',7,str(int(v)))
  for v in xt:put(X(v)-5,y-108,'R',7,str(v))
  put(x+24,y-119,'R',7,'Вторая часть импульса, мкс' if not panel else label)
  for j,color in enumerate([teal,'#AF451D']):
   if panel==0:
    z=sorted([(float(r['main_us']),float(r['length_nm'])) for r in rows[25:49] if int(r['gap_us'])==10*j])
    legend=['Без паузы','Пауза 10 мкс'][j]
   else:
    z=sorted([(float(r['offset_mm']),float(r[['cold_nm','hot_nm'][j]])) for r in rows[49:69] if r['chi']=='0.1'])
    legend=['Холодный','Горячий'][j]
   put(x+10+j*98,y-11,'B',7,legend,color)
   c.setStrokeColor(HexColor(color));c.setFillColor(HexColor(color))
   for (a,b),(m,n) in zip(z,z[1:]):c.line(X(a),Y(b),X(m),Y(n))
   for a,b in z:c.circle(X(a),Y(b),1.6,fill=1,stroke=0)
for i,page in enumerate(Path('report.md').read_text().split('---\n'),1):
 put(39,h-34,'B',9,'GARDENIA    /    03                                         ТЕПЛОВАЯ ПАМЯТЬ     /     № 20',teal)
 c.setStrokeColor(HexColor('#9DBFBF'));c.line(39,h-45,w-39,h-45)
 put(39,26,'R',8,'Для обсуждения соавторами     /     Согласование не завершено')
 put(w-72,26,'B',9,str(i)+' / 8',teal)
 for step in range(12):
  n=10.4-.15*step;y=h-74;items=[]
  for t in page.strip().splitlines():
   if not t:continue
   if i==5 and re.search(' {4,}',t):
    for j,cell in enumerate(re.split(' {4,}',t)):
     items.append((44+100*j,y,'B' if t.startswith('Пауза') else 'R',n,cell,teal if t.startswith('Пауза') else navy))
    y-=19;continue
   if t=='@plot':items.append((0,y,'R',1,'@plot',teal));y-=128;continue
   title=t.startswith('# ');sub=t.startswith('## ');ref=t.startswith('[')
   f='B' if title or sub or ref else 'R'
   size=17 if title else 12 if sub else n
   if sub:y-=4
   for l in simpleSplit(t.lstrip('# '),f,size,w-78):
    items.append((39,y,f,size,l,teal if sub or ref else navy));y-=size*1.32
   y-=6
  if y>31:break
 assert y>31
 for item in items:
  if item[4]=='@plot':chart(item[1]);continue
  put(*item)
  if item[4].startswith('[3]'):c.linkURL('https://publikationen.bibliothek.kit.edu/1000073652/4324619',(39,item[1]-2,w-39,item[1]+10))
  if '• 10.' in item[4]:c.linkURL('https://doi.org/'+item[4].split('• ')[-1],(39,item[1]-2,w-39,item[1]+10))
 print(i,n,y)
 c.showPage()
c.save()

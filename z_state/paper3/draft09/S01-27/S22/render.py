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
w,h=A4;c=Canvas('Gardenia_Paper3_Study22_RU.pdf',pagesize=A4)
c.setTitle('Gardenia • Конечные фронты ECCD')
teal='#00746D';navy='#19354E'
def put(x,y,f,n,t,col=navy):
 c.setFillColor(HexColor(col)); c.setFont(f,n); c.drawString(x,y,t)
for i,page in enumerate(Path('report.md').read_text().split('---\n'),1):
 put(39,h-34,'B',9,'GARDENIA    /    03                                         ТЕПЛОВАЯ ПАМЯТЬ     /     № 22',teal)
 c.setStrokeColor(HexColor('#9DBFBF'));c.line(39,h-45,w-39,h-45)
 put(39,26,'R',8,'Для обсуждения соавторами     /     Согласование не завершено')
 put(w-72,26,'B',9,str(i)+' / 6',teal)
 for step in range(12):
  n=11.3-.15*step;y=h-74;items=[]
  for t in page.strip().splitlines():
   if not t:continue
   if i==4 and "          " in t:
    for j,cell in enumerate(re.split(" {4,}",t)):
     items.append((40+103*j,y,"B" if t.startswith("Фронт") else "R",10.8,cell,teal if t.startswith("Фронт") else navy))
    y-=19;continue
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
  put(*item)
  if item[4].startswith('[3]'):c.linkURL('https://publikationen.bibliothek.kit.edu/1000073652/4324619',(39,item[1]-2,w-39,item[1]+10))
  if '• 10.' in item[4]:c.linkURL('https://doi.org/'+item[4].split('• ')[-1],(39,item[1]-2,w-39,item[1]+10))
 print(i,n,y)
 c.showPage()
c.save()

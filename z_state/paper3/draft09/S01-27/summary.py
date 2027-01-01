from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.utils import simpleSplit
from reportlab.lib.pagesizes import A4
for name,s in [('R',''),('B','-Bold')]:pdfmetrics.registerFont(TTFont(name,'/usr/share/fonts/truetype/dejavu/DejaVuSans'+s+'.ttf'))
w,h=A4
c=canvas.Canvas('Gardenia_Paper3_DRAFT07_Report_RU.pdf',pagesize=A4,invariant=True)
c.setTitle('Gardenia • Тепловая память • Проверка DRAFT07');c.setAuthor('Gardenia')
ink='#183451';green='#006C69';rust='#9B3B1D'
def label(x,y,font,size,s,color=ink,right=False):
 c.setFillColor(HexColor(color));c.setFont(font,size)
 (c.drawRightString if right else c.drawString)(x,y,s)
def grid(y):
 for i,row in enumerate([('Пара и шкала','Общие','Ширина','Мощность','Обе'),('B · 3 нм / 1 ppm','18,81','6,74','4,81','−7,27'),('B · 400 нм / 100 ppm','18,80','−1591','−1382','−2992'),('S22 · 3 нм / 1 ppm','2448,83','2436,78','2434,85','2422,78'),('S22 · 400 нм / 100 ppm','2446,81','839,61','1048,99','−560,25')]):
  c.setFillColor(HexColor(green if i==0 else '#F0F6F7' if i%2 else '#FAFBFC'));c.rect(38,y-5,w-76,18,fill=1,stroke=0)
  for j,t in enumerate(row):label([44,297,377,475,550][j],y,'B' if not i or j==4 else 'R',9.6,t,'#ffffff' if not i else rust if t.startswith('−') else ink,j>0)
  y-=18
 return y-5
for no,page in enumerate(Path('report.md').read_text().split('---\n'),1):
 for it in range(19):
  items=[];y=h-78;sz=11.3-it*.125
  for l in page.strip().splitlines():
   if l=='[GRID]':items.append(('table',y-4));y-=99;continue
   title=l.startswith('# ');sub=l.startswith('## ');n=17 if title else 12 if sub else sz
   if sub:y-=4
   for t in simpleSplit(l.lstrip('# '),'B' if title or sub else 'R',n,w-78):
    items.append(('line',y,'B' if title or sub else 'R',n,t,green if sub else ink)); y-=n*1.33
   y-=6
  if y>30:break
 assert y>30
 print(no,sz,y)
 label(39,h-34,'B',9,'GARDENIA   /   03      ТЕПЛОВАЯ ПАМЯТЬ',green)
 label(w-39,h-34,'B',9,'DRAFT 07     /     S26–S27',green,True)
 c.setStrokeColor(HexColor('#94BCBB'));c.line(39,h-45,w-39,h-45)
 for k in items:
  if k[0]=='line':label(39,*k[1:])
  else:grid(k[1])
 label(39,24,'R',8,'Внутренняя проверка   /   Для обсуждения соавторами')
 label(w-39,24,'B',9,f'{no} / 3',green,True);c.showPage()
c.save()

from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
for f,t in [('d',''),('b','-Bold')]:pm.registerFont(TTFont(f,'/usr/share/fonts/truetype/dejavu/DejaVuSans'+t+'.ttf'))
c=canvas.Canvas('Gardenia_Paper3_diagnostics_RU.pdf',pagesize=(595,842))
c.setTitle('Gardenia • Диагностика поглощения')
blue='#12334c';teal='#00746d'
def put(x,y,s,n=10,f='d',color=blue):
 c.setFillColor(color);c.setFont(f,n);c.drawString(x,y,s)
for num,page in enumerate(open('report.txt').read().split('~'),1):
 put(40,800,'GARDENIA     /     Статья 3     •     Рабочая записка 08',10,'b',teal)
 put(40,30,'Тепловая память магнитного острова     /     Модельный расчёт',9)
 put(507,30,str(num)+' / 5',9,'b')
 y=760
 for s in page.strip().splitlines():
  if s.startswith('#'):
   n=16 if s[1]!='#' else 12
   if s.startswith("## ["): c.linkURL(open("refs.txt").read().splitlines()[int(s[4])-1],(40,y-11,550,y+10))
   y-=6;put(40,y,s.strip('# '),n,'b',blue if n==17 else teal);y-=22
  elif s.startswith('|'):
   c.setFillColor('#ecf5f4');c.rect(40,y-6,515,19,fill=1,stroke=0)
   for x,t in zip([45,169,291,444],s.split('|')[1:]):put(x,y,t,9)
   y-=22
  else:
   n=10.65;line=''
   for word in s.lstrip('=').split():
    if pm.stringWidth(line+' '+word,'d',n)>514:put(40,y,line,n);line='';y-=15.4
    line=(line+' '+word).strip()
   put(40,y,line,n,'d',teal if s.startswith('=') else blue);y-=21
 print(num,y)
 c.showPage()
c.save()

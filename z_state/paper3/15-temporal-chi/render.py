from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
for f,t in [('d',''),('b','-Bold')]:pm.registerFont(TTFont(f,'/usr/share/fonts/truetype/dejavu/DejaVuSans'+t+'.ttf'))
c=canvas.Canvas('Gardenia_Paper3_chi15_RU.pdf',pagesize=(595,842))
c.setTitle('Gardenia • Температурная память и перенос')
blue='#12334c';teal='#00746d'
def put(x,y,s,n=10,f='d',color=blue):
 c.setFillColor(color);c.setFont(f,n);c.drawString(x,y,s)
for num,page in enumerate(open('report.txt').read().split('~'),1):
 put(40,800,'GARDENIA     /     Статья 3     •     Рабочая записка 15',10,'b',teal)
 put(40,30,'Тепловая память магнитного острова     /     Модельный расчёт',9)
 put(507,30,str(num)+' / 5',9,'b')
 y=760
 for s in page.strip().splitlines():
  if s.startswith('#'):
   n=16 if s[1]!='#' else 12
   y-=6;put(40,y,s.strip('# '),n,'b',blue if n==17 else teal);y-=22
  elif s.startswith('|'):
   c.setFillColor('#ecf5f4');c.rect(40,y-6,515,19,fill=1,stroke=0)
   for x,t in zip([45,169,291,444],s.split('|')[1:]):put(x,y,t,9)
   y-=22
  else:
   n=10.95;line=''
   if s.startswith("["):c.linkURL("https://doi.org/10.1088/0029-5515/48/11/115005" if s[1]=="1" else "https://doi.org/10.1103/PhysRevLett.120.245001" if s[1]=='2' else "https://doi.org/10.1088/1741-4326/ae8679" if s[1]=='3' else "https://github.com/nsdmlk/Gardenia/tree/paper3-thermal-memory/z_state",(40,y-5,550,y+12))
   for word in s.lstrip('=').split():
    if pm.stringWidth(line+' '+word,'d',n)>514:put(40,y,line,n);line='';y-=16.3
    line=(line+' '+word).strip()
   put(40,y,line,n,'d',teal if s.startswith('=') else blue);y-=21
 print(num,y)
 c.showPage()
c.save()

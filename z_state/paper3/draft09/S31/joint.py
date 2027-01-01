"""Reprove every row rather than merely testing a few sample values."""
from law import *
import csv
def barrier(w,x,c):
 # actual edge depth bracket; integrate the polynomial about the axis.
 a=w/2;t=a*x
 z=I(max(t.l,(a-e).l),max(t.h,(a-e).h))
 def primitive(u,v):
  return (v-u)*(v+u)*(I('.5')-c*((u*u)+(v*v))/(12*d*d))
 return 10*primitive(t,z)+40*primitive(z,a)
def cell(w,v,n):
 # normalized x, common interpolation profiles on each radial box
 sums=[I(0) for _ in range(4)]
 T=[(I(c),I(L)/1000) for c,L in [(0,20),(80,22),(120,23),(145,24)]]
 a=kg(w)
 for j in range(n):
  l=I(j)/n;r=I(j+1)/n
  b=a*(-(v*r/(2*d))**2).exp()/B0
  u=263*barrier(v,l,I('.88'))
  h=barrier(w,r,I(1))
  gh=b*P(u);mh=1+psi(u)
  for i,(coeff,L) in enumerate(T):
   y=coeff*h
   assert y.l>=0 and y.h<=u.h
   top=gh-L*mh
   bottom=b*P(y)-L*(1+psi(y))
   sums[i]+=I(min(top.l,bottom.l))
 return [(z/n).l for z in sums]
def main():
 # Original numbers are read only for comparison, never as input to the bounds.
 assert I('.07')-I('.042')*high/d>0
 n=512
 results={}
 for j in range(90):
  a=15000+40*j
  z=cell(I(a)/10**6,I(a+40)/10**6,n)
  for k,v in enumerate(z):results[(a,(0,80,120,145)[k])]=v
  if j%15==0:print(j,'bins processed',flush=True)
 assert len(results)==360
 reports=[]
 with open('original.csv') as f:
  for r in csv.DictReader(f):
   w,c=int(r['Wlo_um']),int(r['lower_multiplier'])
   assert int(r['Whi_um'])==w+40 and int(r['L_um_s'])=={0:20000,80:22000,120:23000,145:24000}[c]
   z=results.pop((w,c))
   ref=I(int(r['surplus_1e-15_m_s']))/10**15
   gap=I(z)-ref
   reports.append([w,c,z,ref.l,gap.l])
 with open('new.csv','w',newline='') as f:
  out=csv.writer(f);out.writerow(['left_um','C','certified_m_s','S30_lower_m_s','extra_margin_m_s']);out.writerows(reports)
 assert not results and len(reports)==360
 for c,other in zip([0,80,120,145],[393,875,817,216]):
  assert min(v for w,i,v,_,_ in reports if i==c)>D(other)/10**6
  assert min(old for w,i,v,old,_ in reports if i==c)>D('.00025')
  print('C',c,'minimum',min((v,w) for w,i,v,_,_ in reports if i==c))
 print('smallest surplus above original row',min(i[4] for i in reports))
 assert min(i[4] for i in reports)>0
 print('PASS')
if __name__=='__main__':main()

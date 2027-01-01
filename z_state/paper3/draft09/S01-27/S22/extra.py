import run as m
import csv
regular=m.program
def fast(R):
 amp=min(1,260/(R+10))
 return [(R,0,amp),(max(0,130-(R+10)/2),amp,amp),(10,amp,0)]
with open('extra.csv','w') as out:
 wr=csv.writer(out)
 wr.writerow('R fall method N cold_nm hot_nm gap_nm off_nm scale cold_end_nm hot_end_nm cold_pp hot_pp'.split())
 for R in [100,300,1000]:
  for fn in (regular,fast):
   m.program=fn
   for fv,n in [(1,96),(0,96)]:
    c,_=m.root(n,fv,R,False,.1);h,_=m.root(n,fv,R,True,.1)
    for scale in [.99,1,1.01]:
     x=(c+h)/2
     a,b=m.trial(n,fv,R,x,False,scale)
     d,e=m.trial(n,fv,R,x,True,scale)
     wr.writerow([R,fn(R)[2][0],'FV' if fv else 'FD',n,c,h,h-c,x,scale,a,d,b,e]);out.flush()

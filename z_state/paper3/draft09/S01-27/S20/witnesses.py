import csv
from numeric import trial
from scipy.special import ndtr
with open('witness.csv','w') as out:
 w=csv.writer(out)
 w.writerow(['scheme','n','W0minusU_nm','chi','delta_mm','eta','cold_nm','hot_nm','coldS_pp','hotS_pp'])
 for method,n in [('SP',48),('FV',128)]:
  for c,delta,err in [(.1,0,0),(.1,0,-.01),(.1,0,.01),(.1,1.5,-.01),(.1,5,0),(.4,0,-.01),(.1,0,.02)]:
   cold,sc=trial(n,method,10,85,4038,False,1.98*(1+err),delta/1000,c)
   hot,sh=trial(n,method,10,85,4038,True,1.98*(1+err),delta/1000,c)
   row=[method,n,4038,c,delta,err,cold,hot,sc,sh]
   w.writerow(row);out.flush()
   if delta==0 and c==.1 and abs(err)<=.01:assert cold>0>hot and sc<29.195 and sh>30.16
   if delta==5:assert cold>hot>0 and sh<29.677
assert ndtr(-.382/.23)<.05 and ndtr(1.64485-3.10)>.072
print('PASS')

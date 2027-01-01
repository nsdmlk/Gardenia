import numpy as np
import csv
def read(f):
 with open(f) as h:return list(csv.reader(h))[1:]
x,y=map(read,['checks.csv','reference.csv'])
assert len(x)==len(y)==66
for a,b in zip(x,y):
 assert a[:6]==b[:6]
 assert np.max(abs(np.array(a[6:],float)-np.array(b[6:],float)))<.0001
for c,r in [(.1,.25),(.1,.1),(.4,.25)]:
 for t in [120,200]:
  rows=[row for row in x if float(row[2])==c and float(row[3])==r and int(row[5])==t]
  assert len(rows)==5
  assert abs(float(rows[2][8])-float(rows[-1][8]))<.01
print('66 rows PASS')

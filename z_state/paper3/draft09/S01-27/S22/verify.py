import csv,math
from run import program
def rows(f):
 with open(f+'.csv') as h:return list(csv.reader(h))[1:]
for file,ref,k,n in [('data','reference',4,28),('extra','extra_ref',4,36)]:
 x,y=rows(file),rows(ref)
 assert len(x)==len(y)==n
 for a,b in zip(x,y):
  assert a[:k]==b[:k] and len(a)==len(b)
  assert max(abs(float(c)-float(d)) for c,d in zip(a[k:],b[k:]))<.001
a=rows('data')
for i in range(0,20,5):
 for j,tol in [(6,.005),(11,.004)]:
  assert abs(float(a[i+2][j])-float(a[i+4][j]))<tol
for R in (100,300,1000):
 p=program(R)
 assert abs(sum(t*(a+b)/2 for t,a,b in p)-130)<1e-8
 x=[r for r in rows('extra') if int(r[0])==int(r[1])==R and r[2]=='FV']
 gap=min(float(r[12]) for r in x)-max(float(r[11]) for r in x)
 print(R,'min gap pp',gap,'equivalent dose time us',math.sqrt(20*R/p[0][2]))
 assert gap<.9401
 assert all(float(r[9])>0>float(r[10]) for r in x) == (R<1000)
assert math.sqrt(9e8*20e-6)*(.9*.016539+1.9998*4.365364*2e-6/(.01904*math.sqrt(math.pi)))<2.08
assert 1.21*math.exp(-15200*.003)<3e-20
print('PASS')

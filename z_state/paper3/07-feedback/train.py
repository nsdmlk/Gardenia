from itertools import product
import csv,subprocess
def sample(n,dt,file):
 grid=list(product([40,80,120,140,160,200],[1,2,3,4,6],[10,30,100,300]))
 grid=[a for a in grid if a[1]!=1 or a[2]==10]
 lines=[f'{p} {l} 0.1 2 {prof} {k} {g}' for l,k,g in grid for p,prof in [(1.9998,0),(1.9602,2)]]
 vals=subprocess.run(['./train',str(n),str(dt)],input='\n'.join(lines)+'\n',capture_output=True,text=True,check=True).stdout.splitlines()
 assert len(vals)==2*len(grid)
 res=[]
 for i,(l,k,g) in enumerate(grid):
    a,b=[float(s.split()[0]) for s in vals[2*i:2*i+2]]
    res.append([l,k,g if k>1 else 0,a,b,(b-a)/2])
 with open(file,'w') as f:
    w=csv.writer(f);w.writerow(['total_us','pulses','gap_us','cold_nm','hot_nm','radius_nm']);w.writerows(res)
 for k in [1,2,3,4,6]:print(max((r for r in res if r[1]==k),key=lambda r:r[-1]))
sample(48,2,'train.csv')
sample(96,1,'train96.csv')

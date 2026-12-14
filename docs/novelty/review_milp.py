"""Independent audit, no Gardenia imports. Units ms."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import lil_matrix
root=Path(__file__).parent
with (root.parents[1]/'src/gardenia/data/table2.csv').open() as f:
    data=sorted(csv.DictReader(f),key=lambda r:tuple(map(float,[r['delay_seconds'],r['w0_m'],r['offset_m']])))
V=np.rint([[1000*float(row['t'+s+'_pub_seconds']) for s in 'AB'] for row in data]).reshape(20,6)
def solve(clock,mode,cap=70000):
    # signed errors, absolute errors, changed bits, cross-order bits, clock, max
    N=462
    lo=np.zeros(N);hi=np.full(N,70000.)
    lo[:120]=-V.ravel();hi[:120]-=V.ravel()
    hi[240:460]=1
    lo[460],hi[460]=(0,2000) if clock is None else (clock,clock)
    hi[461]=cap
    integrality=np.zeros(N);integrality[360:460]=1
    if mode=='count':integrality[240:360]=1
    rows=[];rhs=[]
    def add(row,b):
        rows.append(row);rhs.append(b)
    for i in range(120):
        for sign in [-1,1]:add({i:sign,i+120:-1},0)
        add({120+i:1,240+i:-70000},0)
        add({120+i:1,461:-1},0)
        if i%60<54:add({i:1,i+6:-1},V.ravel()[i+6]-V.ravel()[i])
    for i in range(10):
        for j in range(10):
            bit=360+i*10+j
            if i<9:add({bit:1,bit+10:-1},0)
            if j<9:add({bit+1:1,bit:-1},0)
            for k in range(6):
                x=6*j+k;y=60+6*i+k
                gap=V.ravel()[y]-V.ravel()[x]
                add({y:1,x:-1,460:-1,bit:-72000},-gap)
                add({y:-1,x:1,460:1,bit:72000},72000+gap)
    obj=np.zeros(N)
    obj[{'count':slice(240,360),'sum':slice(120,240),'max':461}[mode]]=1
    A=lil_matrix((len(rows),N))
    for j,row in enumerate(rows):
        for i,v in row.items():A[j,i]=v
    res=milp(obj,integrality=integrality,bounds=Bounds(lo,hi),constraints=LinearConstraint(A.tocsr(),-np.inf,rhs),options={'mip_rel_gap':0})
    assert res.success and max(A@res.x-rhs)<1e-4,res.message
    print(clock,mode,cap,res.fun,res.mip_dual_bound,res.x[460],flush=True)
    return res.fun
if __name__=='__main__':
    for clock,expected in [(None,[51.75,285,3]),(0,[525.5,15124,22]),(2000,[101,2371,22])]:
        for mode,goal in zip(['max','sum','count'],expected):
            assert abs(solve(clock,mode)-goal)<1e-4
    assert abs(solve(None,'count',51.75)-6)<1e-4

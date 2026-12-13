"""Independent assignment check. All breakpoints in ms are integers."""
from pathlib import Path
import numpy as np
from scipy.optimize import linear_sum_assignment
a=np.loadtxt(Path(__file__).resolve().parents[2]/'src/gardenia/data/table2.csv',delimiter=',',skiprows=1)
def times(d):
 b=a[a[:,2]==d]
 return np.rint(1000*b[np.lexsort((b[:,1],b[:,0])),3:]).astype(int).reshape(10,6)
D=times(2)[:,None,:]-times(0)[None,:,:]
def check(c):
 w=np.minimum((D>c+1).sum(2),(D<c-1).sum(2))
 return int(w[linear_sum_assignment(w,maximize=True)].sum())
out=(check(0),check(2000),min(check(v/2) for v in range(4001)))
assert out==(22,22,3)
print(out)

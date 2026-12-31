"""Bracket numerical changes of sign. No claim of a unique crossing."""
import numpy as np
from experiment import compare, write, scan

def crossing(rows,key):
    lo,hi=[(a,b) for a,b in zip(rows,rows[1:]) if a[key]>1>b[key]][0]
    r=lo["ratio"]+(hi["ratio"]-lo["ratio"])*(lo[key]-1)/(lo[key]-hi[key])
    print(f"{key} in [{lo['ratio']}, {hi['ratio']}], interpolated {r:.8f}, {r*scan.TAU*1000:.6f} us",flush=True)

if __name__=="__main__":
    rows=[]
    for n,tol,p in [(96,2e-9,1.9),(192,2e-10,1.9),(384,2e-10,1.9),
                    (384,2e-11,1.9),(192,2e-10,1.881),(192,2e-10,1.919)]:
        ratios=np.array([0.,.74,.747,.749,.76,.98,.989,.991,.993,.995,1.01])
        block=compare(n,tol,ratios,p,False)
        for key in ("full_pct","hc_pct"):
            crossing(block,key)
        rows.extend(block)
    write("refined.csv",rows)
    print("PASS")

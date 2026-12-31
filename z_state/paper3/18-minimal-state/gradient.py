"""Extra class with a 1.8 per metre bound at preparation (time zero)."""
import numpy as np
from experiment import compute, write, scan

def capped(x):
    return np.minimum(.009,1.8*(scan.U+.003)*(1-x)/2000)

if __name__=="__main__":
    rows=[]
    for n,tol in [(96,2e-9),(192,2e-10),(384,2e-10)]:
        ratios=np.array([0.,.7,.75,.8,.81,.82,.83,.84,.85,.86,.87,.88,.89,.9,.95,1.])
        lower=compute("capped",capped,ratios,n,tol,1.9)
        upper=compute("zero",lambda x: 0*x,ratios,n,tol,1.9)
        contrast=100*(upper/lower-1)
        assert np.all(np.diff(contrast)<0)
        r=np.interp(1.,contrast[::-1],ratios[::-1])
        assert .75 < r < .95
        print(n,tol,"zero delay (%)",contrast[0],"linear interpolation",
              r,"delay (us)",1000*r*scan.TAU,flush=True)
        for i,t in enumerate(ratios):
            rows.append(dict(n=n,ratio=t,delay_us=t*scan.TAU*1000,
                             zero_us=upper[i]*1000,capped_us=lower[i]*1000,
                             excess_pct=contrast[i]))
    write("gradient.csv",rows)
    print("PASS")

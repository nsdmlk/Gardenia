"""Extremal thresholds and equal-mean tests for Paper 3. Time unit ms."""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"17-delay"))
import scan

def compute(name, profile, ratios, n, tol, power):
    series = scan.run_case(n, tol, name, ratios, profile=profile,
                           power=power, nominal_only=True)
    return np.array([entry[0] for entry in series])

def compare(n,tol,ratios,power,extended):
    profiles = {"zero":lambda x: 0*x, "flat_limit":lambda x: .009+0*x,
                "cold":lambda x: .00002*np.cos(np.pi*x/2),
                "hot":lambda x: .009*np.cos(np.pi*x/2)}
    if extended:
        # All four have mean 0.0045, with distinct central values.
        profiles.update({"tri":lambda x:.009*(1-x),
                         "parabola":lambda x:.00675*(1-x**2),
                         "quartic":lambda x:.005625*(1-x**4),
                         "power16":lambda x:.00478125*(1-x**16),
                         "near_flat":lambda x:.009*(1-x**32)})
    data = {key:compute(key,fun,ratios,n,tol,power) for key,fun in profiles.items()}
    assert all(np.all(data['flat_limit']-1.e-10 <= arr) and
               np.all(arr <= data['zero']+1.e-10) for arr in data.values())
    rows = []
    for i,ratio in enumerate(ratios):
        row = dict(n=n,rtol=tol,power=power,ratio=ratio,delay_us=ratio*scan.TAU*1000)
        row.update({key+"_us":val[i]*1000 for key,val in data.items()})
        for label, high,low in [("full","zero","flat_limit"),("hc","cold","hot")]:
            row[label+"_pct"] = 100*(data[high][i]/data[low][i]-1)
        if extended:
            values=[data[key][i] for key in ('tri','parabola','quartic','power16')]
            row['same_mean_pct'] = 100*(max(values)/min(values)-1)
            assert row['same_mean_pct'] < .91
        rows.append(row)
    print("n",n,"tol",tol,"power",power,flush=True)
    for r in rows:
        print(f"{r['ratio']:.6f} full {r['full_pct']:.8f}% hc {r['hc_pct']:.8f}%"
              + (f" same_mean {r['same_mean_pct']:.8f}%" if extended else ""),flush=True)
    return rows

def write(name,rows):
    with (HERE/name).open("w",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

if __name__=="__main__":
    times=np.array([0.,.25,.5,.735,.75,.9,1.,1.05,1.1,1.25,1.5,1.85,2.,3.,5.])
    rows=compare(96,2e-9,times,1.9,True)
    write("profiles.csv",rows)
    assert rows[0]["full_pct"]>1>rows[-1]["full_pct"]
    print("PASS")

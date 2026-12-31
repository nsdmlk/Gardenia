"""Grid and tolerance checks near two independently defined crossovers."""
import csv
import numpy as np
from scan import HERE, TAU, scan

if __name__ == "__main__":
    rows = []
    for n, tol in [(96,2.e-9),(192,2.e-10),(384,2.e-10),(384,2.e-11)]:
        a, b, c, d, e, f = block = scan(n,tol,np.array([0.,.0402,.0404,.07,.735,.745]))
        rows.extend(block)
        assert b["robust_ns"] > 0 > c["robust_ns"]
        assert e["saving_pct"] > 1 > f["saving_pct"]
        assert d["shape_gap_ps"] > a["shape_gap_ps"] > 0
        for lo, hi, key, target in [(b,c,"robust_ns",0.),(e,f,"saving_pct",1.)]:
            t = lo["ratio"]+(hi["ratio"]-lo["ratio"])*(lo[key]-target)/(lo[key]-hi[key])
            print(n,tol,key,"interpolation",t,"time (us)", t*TAU*1000,
                  "endpoints",lo[key],hi[key],flush=True)
    with (HERE/'refinement.csv').open('w',newline='') as stream:
        writer = csv.DictWriter(stream,fieldnames=rows[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("PASS")

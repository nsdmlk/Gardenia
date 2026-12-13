"""Replay the numerical stress test with unchanged Gardenia coefficients."""
import csv
from pathlib import Path
import numpy as np
from noise import metrics
import numerical_test as test
with (Path(__file__).with_name('solver_noise.csv')).open('w',newline='') as f:
 w=csv.writer(f)
 w.writerow(['rtol','max_step_s','split','clock_ms','any_free','large_free','large_0','count_0','large_2','count_2'])
 for tol,step in [(1e-3,5),(1e-3,.5),(1e-5,5),(1e-7,5),(1e-9,5)]:
  for split in [False,True]:
   z=np.rint(test.run(tol,step,split)*1000)
   for c in [2000,0]:
    a=z.copy()
    a[1]-=2000-c
    w.writerow([tol,step,split,c,*metrics(a[None])[0].astype(int)])

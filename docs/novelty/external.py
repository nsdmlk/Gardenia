"""Comparison of published post-switch durations. No model parameters fitted."""
from itertools import combinations
from fractions import Fraction
from pathlib import Path
import csv
root=Path(__file__).resolve().parent
t=[16000,18000,24000]
D=[[26900,15100,14500],[27800,15000,14200],[28300,15400,13200]]
assert all(D[i+1][0]>D[i][0] and D[i+1][2]<D[i][2] for i in [0,1])
pairs=list(combinations(range(3),2))
def diff(i,j):return [v-u for u,v in zip(D[i],D[j])]
def check(lam):
 return sum(min(z)<0<max(z) for i,j in pairs for z in [[a+lam*(t[j]-t[i]) for a in diff(i,j)]])
with (root/'external.csv').open('w',newline='') as f:
 w=csv.writer(f)
 w.writerow(['t1_tauA','t2_tauA','weak_delta','moderate_delta','strong_delta','error_bound_tauA','lambda_min'])
 for i,j in pairs:
  z=diff(i,j)
  bound=min(-min(z),max(z))/2
  lim=Fraction(-min(z),t[j]-t[i])
  w.writerow([t[i],t[j],*z,bound,str(lim)])
  print(t[i],t[j],z,bound,lim)
assert check(0)==3 and check(1)==0 and check(Fraction(1,6))==0
print('inversions by channel', [sum(diff(i,j)[k]<0 for i,j in pairs) for k in range(3)])
# Li et al. Fig. 8. Manual marker centres, image 900x681 pixels
for mode,y in [('3/2',[527,449,377,310]),('2/1',[536,323,187,145])]:
 ms=[100+(67-v)*20/147 for v in y]
 gaps=[ms[j]-ms[i] for i,j in combinations(range(4),2)]
 print(mode,[round(v,2) for v in ms],'min gap ms',round(min(gaps),2))
 assert min(gaps)>2*5*20/147


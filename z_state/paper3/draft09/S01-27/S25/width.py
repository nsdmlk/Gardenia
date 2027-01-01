from run import *
# One micrometre physical perturbation, hold normalized profile and filters of B fixed.
# S22 re-evaluates the same physical slope/precooling prescription.
for k in [499,501]:
 for s in [-1,1]:I[k,s]=I[500,s]
if __name__=='__main__':
 with open('width.csv','w') as f0:
  with open('results.csv') as src:f0.write(src.readline())
  out=csv.writer(f0)
  for tag in ['S22','B']:
   for name in ['ramp','rise']:
    for off in [499,501]:out.writerow(calculate([off,tag,name,'base',64,'FV']))

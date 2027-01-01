import numpy as np
def values(path):
 for line in open(path):
    if line.startswith('hot root'):
        yield [float(t) for t in line.split()[-4:]]
    else:
        yield list(map(float,line.split()))
a=list(values('numeric.txt'));b=list(values('grid.out'))
assert len(a)==len(b)==18
for x,y in zip(a,b):
 np.testing.assert_allclose(x,y,atol=2e-8,rtol=1e-6)
print("Finite-volume results agree within tolerance")

from lower import *
from geo import grid
grid()
assert D('.0072')*pi/u<D('1.8')
for x,r,t,e in [(6,.05,'.0859','.0108'),(6,.1,'.1395','.0376'),(6,.2,'.15526','.0455'),(1.4,.2,'.08744','.0260'),(1.4,.5,'.15497','.0598'),(6,.5,'.1566','.0461')]:
    a,b=bound(x,.08,r,.25)
    assert a+2*D(e)<D(t)<b-2*D(e)
    print(x,r,float(a),float(b))
for x,cap,th in [(6,'.001','.1091'),(1.4,'.002','.07986')]:
    a,b=bound(x,.01,.001,.375,cap)
    assert a+D('.04')<D(th)<b-D('.04')
    print('hybrid',x,float(a),float(b))
P0=pmax*q*L/(D('.016')*sq(pi))*(F+D('.03'))
assert D('.0001')+P0<D('.000203')
# Time-average during first probe, symmetric normalized Gaussian kernel
sig=D('.015')/sq(8*I.ln(D(2)))
mass=D(0)
for i in range(256):
    s=u*(i+1)/512
    mass+=2*(u/512)*I.cos(pi*s/u)*E(-(s**2+D('.002')**2)/(2*sig**2))/(sig*sq(2*pi))
hot=mass*D('.0072')*rr(rate(D('.4'),u)*D('.01'))
print('Gaussian',float(hot.a),float((D('.0001')+P0/2).b))
assert hot>D('.00188')+D('.00170') and D('.0001')+P0/2+D('.00170')<D('.00188')

"""Mixed boundary check, with diffusion time t; E=1 and E=1-x/2."""
from mpmath import mp
mp.dps=55
k=mp.pi/2
t=mp.mpf('.2')
for slope in [0,mp.mpf('.5')]:
 E=lambda x:1-slope*x
 v=lambda x,s:mp.cos(k*x)*mp.exp(-k*k*s)
 integral=lambda s:mp.quad(lambda x:E(x)*v(x,s),[0,1])
 eps=mp.mpf('1e-12')
 diff=(integral(t+eps)-integral(t-eps))/(2*eps)
 edge=-E(1)*k*mp.exp(-k*k*t)
 bulk=slope*(v(1,t)-v(0,t))
 assert edge<0 and bulk<=0 and abs(diff-edge-bulk)<mp.mpf('1e-21')
 if slope==0:assert bulk==0 and abs(diff+k*mp.exp(-k*k*t))<mp.mpf('1e-21')
 print('slope, derivative, edge, bulk',*[mp.nstr(a,17) for a in (slope,diff,edge,bulk)])
print('PASS')

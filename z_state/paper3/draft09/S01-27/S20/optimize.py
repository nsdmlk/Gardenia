from certificate import *
for gap in [0,10]:
 best=(-1,)
 for t in range(65,116):
  z=".0165126"
  c,h,x,y=test(z,[(0,10),(gap,t)])
  assert Uhi+h*D('1e-9')*E(D('.41')*D('.004'))<D(z)
  val=float((h-c).a)
  best=max(best,(val,gap,t,z,float(c.b),float(h.a),float(x.b),float(y.a)))
 print('best',best,flush=True)

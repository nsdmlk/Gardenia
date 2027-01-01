"""S31. Explicit Decimal intervals using the printed Appendix A laws."""
from law import *
import csv
def log(tag,v):
 print(tag,v)
def tests():
 log('U, m',U)
 assert U>'.01650698516' and U<'.01650698517'
 assert e>'.002063' and e<'.002064'
 # Check all intervals, also f and K' near endpoints
 ds=[gradient(I(1000+8*i,1008+8*i)/10**6) for i in range(2200)]
 assert min(v.l for v in ds)>0
 log('lower fprime/s-1',min(v.l for v in ds))
 F=I(drift(low).l,drift(high).h)
 K=I(kick(high).l,kick(low).h)
 Dk=dKick(I(low.l,high.h))
 log('f',F);log('K',K);log('Kprime',Dk)
 assert '-.0008'<F<'.0006' and '.040'<K<'.049' and -3<Dk<0
 assert I('.07')-I('.042')*high/d>0
 # The Gaussian area increases, K decreases. Endpoint products on narrow bins
 upper=max((kick(low+I(i)/10**5)*area(low+I(i+1)/10**5)/B0).h for i in range(360))
 top=p*area(high)/B0
 log('input maximum upper',top.h);log('KA/B maximum upper',upper)
 assert top<'1.7' and upper<D('.0332')
 assert Dk*I('.0006')/K>'-.05'
 # independent initial profiles semianalytically
 v=[]
 for j in range(48):
  k=pi*(2*j+1)/2
  v.append(W0*I('1.799')/k**2*(-I('.000004')*(k/W0)**2).exp())
 rows=[r for r in csv.DictReader(open('initial.csv')) if int(r['off'])==2000]
 assert len(rows)==2 and {r['sign'] for r in rows}=={'1','-1'}
 amps={'22C':[I('.00002')],'22H':v}
 for r in rows:
  amps['B'+('H' if r['sign']=='-1' else 'C')]=[I(r['m'+str(i)]) for i in range(80)]
 for name in ['J','j']:
  z=sum(I(r[name]) for r in rows)/2
  assert 0<z<'.03'
  log(name,z)
 results=[]
 for key,arr in amps.items():
  rem=arr[0]-sum(abs(v)*(2*i+1) for i,v in enumerate(arr) if i)
  mx=sum(abs(v) for v in arr)
  slope=sum(pi*(2*i+1)*abs(v) for i,v in enumerate(arr))/W0
  mean=sum(2*(-1)**i*v/(pi*(2*i+1)) for i,v in enumerate(arr))
  second=sum(v*v for v in arr)/2
  # integrate linear and quadratic Taylor terms including signed cubic remainder
  approx=I('1.5')*mean+I('.375')*second
  M=I((approx-mx*second/16).l,approx.h)
  assert rem>0 and mx<'.02' and slope<4 and 0<M<'.031'
  log(key+' M',M)
  results.append([key,rem.l,mx.h,slope.h,mean.l,mean.h,second.l,second.h,M.l,M.h])
 with open('profiles.csv','w',newline='') as f:
  out=csv.writer(f);out.writerow('id c1_floor max_allowed slope_upper mean_lo mean_hi sq_lo sq_hi M_lo M_hi'.split());out.writerows(results)
 # Corridor and thermal bounds, all velocities SI
 V=abs(F)+K*I('1.7')+Z
 log('speed upper',V.h);assert V<'.09'
 assert W0+T*I('.0006')<'.01854'
 half=high/2;z=(half/d)**2
 assert z<'.24'
 # Integral of a-v, split at e (resistance 40 and 10 s/m^2)
 H=20*e*(2*half-e)+5*(half-e)**2
 assert H<'.000945'
 assert D('.045')*D(40)*D('.0093')<D('.017')
 assert 263*H<'.25' and psi(I('.25'))<1
 sl=263*40*(low/2-e)*(1-z/3)
 assert sl>4 and sl*e>'.02'
 src=I('4.365363490834583')*p/(d*pi.sqrt())
 assert 161<B0*src and src<257
 margin=263*(1-I('.017')/I('.76'))-src
 m1=B0*src-155*(1+I('.017')/I('.76'))
 m2=B0*src-155*780*H/I('.76')
 for t,m in [('Hmax',H),('upper surplus',margin),('lower steady surplus',m1),('lower transient surplus',m2)]:
  log(t,m);assert m>0
 for ms,c in [(1,80),(2,120),(4,145)]:
  dlt=155*(1-(-I(780)*ms/1000).exp())-c
  assert dlt>0; log('floor slack '+str(ms),dlt)
 mu=I(1)/88400+I(1)/15200
 assert mu<'.000078'
 spent=I('.049')*I('.03')*mu+I('.099')*I('.0332')+3*I('.09')*I('1.7')*mu*T
 lower=W0-(I('.0008')+I('.000667'))*T-spent
 # reconstruct delay loss increment by increment, including shortened final window
 dur=I('.0499');pen=1+I(2).ln()+I('.05')*dur
 L=sum(I(dv)/1000*(dur-I(mt)/1000-pen*mu) for dv,mt in [(20,0),(2,1),(1,2),(1,4)])
 upper=W0+T*I('.0006')-p*L
 log('charged lag (s)',pen*mu);log('lower end, m',lower);log('upper end, m',upper)
 assert lower>'.01514' and upper<'.01619'
 # Tail, using independently checked constants of S29
 assert -drift(I('.0162'))>'.00012' and -drift(I('.012'))<'.00414'
 assert kick(I('.001'))<'.54' and kick(I('.012'))<'.058'
 assert p/B0<4 and 4+4*I(88400)/(88400-15200)<9
 assert pi**2*I('.025')/I('.019')**2>683 and I(257)/683<'.38'
 assert pi**2*I('.025')/I('.0162')**2>940
 q=I('.38')*I(19).sqrt()
 assert I('1.5')*q+I('.375')*q**2<'3.52'
 arrival=(I('.003')-I('.058')*9/15200-Z*I('3.52')/940)/I('.00414')
 log('first hit 12mm, elapsed lower s',arrival)
 assert arrival>'.70'
 for t,cap in [('.003','.003'),('.033','1.7e-15'),('.70','1e-280')]:
  m=2*(1+Z/I('.00012'))*I('3.52')/940*(-940*I(t)).exp()
  j=2*I('.54')/I('.00012')*9/15200*(-15200*I(t)).exp()
  log(t+'s bound, s',m+j);assert m+j<cap
  if t=='.003':assert j<'9e-20'
 print('PASS')
if __name__=='__main__':tests()

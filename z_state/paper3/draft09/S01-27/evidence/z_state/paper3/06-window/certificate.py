from mpmath import iv as I
I.dps=35
D=I.mpf
def iv(a,b):return D([str(a),str(b)])
pi=I.pi; exp=I.exp; F=1-exp(-D(1));q=D('4.365363490834583');d=D('.01904')
U=D('.01650698516');Z=D('.0165088');W=iv('.01650698516','.0165088')
r=D('1.9')/I.sqrt(6);h=r*r/D('1021.7582426484306')
K=h*16/pi*4*pi*D('1e-7')*pi**D('1.5')*d*110200/(r*D('5.51')/(D('1.5')*D('6.2')))*(D('.102')/d/W+D('.07')/d**2-D('.021')*W/d**3)
a=(r/100)**2;b=28*(r/50)**2
fp=h*(-1/(D('2.44')*D('1.9')**2)+I.sqrt(r/D('6.2'))/2*((a-W**2)/(W**2+a)**2+(b-W**2)/(W**2+b)**2+3*(D('.015')*r)**2/W**4))
assert D('.38')<fp<D('.39')
M=256
x=[(i+D('.5'))/M for i in range(M)]
def bvals(w):return [w/(d*I.sqrt(pi))*exp(-(y*w/(2*d))**2) for y in x]
def mid(v,B):return sum(v)/M+iv(-1,1)*B/(24*M*M)
B=bvals(U);C=bvals(Z)
beta=mid(B,1);gam=mid(C,1);C2=mid([v*v for v in C],2)
Q=q/(d*I.sqrt(pi))
l=D('1.9602');p=D('1.9998')
def bounds(t,prof,err=1):
 p=D("1.98")*(1+D(str(err))/100);l=D("1.98")*(1-D(str(err))/100)
 L=D(t)/1000000
 v=0;s=0
 for i in range(10):
    k=pi*(i+D('.5'));lam=D('.4')*k*k/U**2
    Bn=mid([a*I.cos(y*k) for a,y in zip(B,x)],1+2*k+k*k)
    H=(1-exp(-lam*L))/(lam*L)
    if prof=='tent':v+=D('1.799')*U*exp(-lam*D('1e-5'))*H*Bn/(k*k)
    elif not i:v+=D('.05' if prof=='high' else '.009')*H*Bn
    s+=2*Bn**2*(1-H)/lam
 # Tail <= .03 * exp(-15)/1000 / (1-exp(-2)) < 2e-11
 v+=iv('-2e-11','2e-11')-D('1e-9')
 assert D('1.799')*Z/2+Q*p*L<D('.026')
 if prof=='high':assert D('.05')+Q*p*L<D('.054') and 8*exp(D('.432'))*exp(-exp(D('.432')))>D('2.6')
 assert 8*exp(D('.208'))*exp(-exp(D('.208')))>D('2.85')
 hot=K*l*L*(beta+D('2.6' if prof=='high' else '2.85')/F*(v+l*q*F/U*s))*(1-D('1e-6'))*10**9
 cold=K*p*L*(gam*(1+3*D('.00002')*exp(3*p*Q*L)/F)+3*p*q/Z*exp(3*p*Q*L)*L/2*C2)*10**9
 print(prof,t,float(cold.b),float(hot.a),float(hot.a)*.9996-float(cold.b))
 if prof=='tent' and t==40:assert cold<1674 and hot>1685
 if prof=='cos' and t==20:assert cold<D('830.6') and hot>D('833.4')
 if err==5:assert cold<431 and hot>439.5
 if err==1.5:assert cold<D('415.8') and hot>D('416.3')
bounds(20,'cos')
bounds(40,'tent')
bounds(10,'tent',1.5)
bounds(10,'high',5)
# Upper bound from mass of initial tent supersolution. The source part
# is bounded by p Q t (F0+3*M), giving an integrated upper bound.
p0=D('1.98');L=D('1e-5')
a=p0*D('.98');b=p0*D('1.02')
bh=K*a*L*(gam+D('2.944')/F*(mid([c*(1-y) for c,y in zip(C,x)],4)*D('1.8')*Z/2+gam*a*Q*L/2*(F+3*D('.026'))))*10**9
bc=K*b*L*beta*(1-D('1e-6'))*D('.9996')*10**9
print('exclusion',float(bh.b),float(bc.a))
assert bh<bc and 8/exp(1)<D("2.944")


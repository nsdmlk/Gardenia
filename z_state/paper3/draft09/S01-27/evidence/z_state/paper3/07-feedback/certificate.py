from mpmath import iv as I
I.dps=35
D=I.mpf
def iv(a,b):return D([str(a),str(b)])
pi=I.pi; exp=I.exp; F=1-exp(-D(1));q=D('4.365363490834583');d=D('.01904')
U=D('.01650698516');Z=D('.016539');W=iv('.01650698516','.016539')
r=D('1.9')/I.sqrt(6);h=r*r/D('1021.7582426484306')
K=h*16/pi*4*pi*D('1e-7')*pi**D('1.5')*d*110200/(r*D('5.51')/(D('1.5')*D('6.2')))*(D('.102')/d/W+D('.07')/d**2-D('.021')*W/d**3)
a=(r/100)**2;b=28*(r/50)**2
fp=h*(-1/(D('2.44')*D('1.9')**2)+I.sqrt(r/D('6.2'))/2*((a-W**2)/(W**2+a)**2+(b-W**2)/(W**2+b)**2+3*(D('.015')*r)**2/W**4))
assert D('.35')<fp<D('.41')
M=256
x=[(i+D('.5'))/M for i in range(M)]
def bvals(w):return [w/(d*I.sqrt(pi))*exp(-(y*w/(2*d))**2) for y in x]
def mid(v,B):return sum(v)/M+iv(-1,1)*B/(24*M*M)
B=bvals(U);C=bvals(Z)
beta=mid(B,1);gam=mid(C,1);C2=mid([v*v for v in C],2)
Q=q/(d*I.sqrt(pi))
l=D('1.9602');p=D('1.9998')
def bounds(t,prof,err=1):
 p=D("1.9")*(1+D(str(err))/100);l=D("1.9")*(1-D(str(err))/100)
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
 assert cold<D('1201.3') and hot>D('1208.2')
 print(t,prof,float(cold.b),float(hot.a))
bounds(30,'tent')
P=D('2.079')
T=D('.001')
L=D('.00001')
coldA=gam*(F+3*(D('.00002')+P*Q*L))
hotA=beta*F+D('2.85')*D('.009')*exp(-D('.1')*pi**2*L/U**2)*mid([v*I.cos(pi*y/2) for v,y in zip(B,x)],8)
print('cold/hot',coldA,hotA)
print('max motion',K*P*gam/F*D('.00003')*10**6,'min second',K*D('1.805')*beta*T*D('.999999')*10**6)
a=D('.9')*Z;V=3*P*Q;decay=D('.1')*pi**2/Z**2-V
Dedge=(a*(1-U/Z)+P*Q*Z**2/D('.8')*(1-(U/Z)**2))/I.cos(I.sqrt(V*Z**2/D('.4')))
bphi=mid([v*I.cos(pi*y/2) for v,y in zip(B,x)],8)
for e in ['.01','.015','.02','.03','.05']:
 e=D(e)
 s=(1+e)*beta*F-(1-e)*(beta*F+gam-beta+3*Dedge*beta)
 b0=(1-e)*3*a*bphi
 val=K*D('1.98')/F*(b0-s-s*I.log(b0/s))/decay*10**6 if s<b0 else D(0)
 if e<D('.011'):assert val<D('.207')
 elif e<D('.016'):assert val<D('.082')
 elif e<D('.021'):assert val<D('.019')
 else:assert s>b0
 print('edge',float(Dedge.b),float(s.a),float(b0.b),val)

assert D('.35')<fp<D('.41') and D('.0447')<K<D('.0448')
assert coldA<D('.29512') and hotA>D('.2983')
assert D('.29512')+D('.0015')<D('.2967')<D('.2983')-D('.0015')
assert K*P*gam/F*D('.00003')*10**6<D('2.04')
assert K*D('1.805')*beta*T*D('.999999')*10**6>37
assert 30*exp(D('.41')*D('.052'))<32
assert D('1.21')*exp(-15200*D('.00097'))<D('1e-6')
assert D('1.21')*exp(-15200*D('.002'))<D('1e-12')
err=D('1.5')+D('.41')*(2+D('2.04'))
assert D('1201.3')+err<D('1204.7')<D('1208.2')-err
assert D('.009')*pi/U*exp(D('.1')*pi**2*D('.00001')/U**2)<D('1.8')
assert D('1.799')*Z/2+P*Q*D('.00003')<D('.026')
assert D('.009')+P*Q*L<D('.026')
assert D('.41')*30*exp(D('.41')*D('.012'))*D('.012')<1
assert V*Z**2/D('.4')<pi**2/4 and decay>0
print('OK')


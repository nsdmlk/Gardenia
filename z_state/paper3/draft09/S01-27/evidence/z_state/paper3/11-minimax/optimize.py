"""Gardenia 11. Interval proof. Time in ms. Run python3 with mpmath and assertions."""
from mpmath import iv as I
I.dps=35
D=I.mpf
def num(i): return D(i)/1000000000
def box(i,j):return D([i,j])/1000000000
def bounds(a,b):return D([a.a,b.b])
def clip(z,y):return D([min(z.a,y.a),min(z.b,y.b)])
def positive(z,y):return D([max(z.a,y.a),max(z.b,y.b)])
def say(*a): print(*(format(float(x),'.10f') for x in a))
C=D('.0164');H=D('.4617');B=D('.0131');R=D('1.09');lam=D('3.6')
p=D('.000124');f=D('.00124');cap=D(48)
def kappa(speed):
    v=D(speed)
    return D('63.22')*(D('1.05')*D('.536')/256*D('11.11')*v**2+2*D('.001')*D('.055')*v)
def opt(x,K,A):return I.sqrt(A*x/(K*x+p))
def J(x):return B+R*I.exp(-lam*(x-D('.01')))
def score(x,t,K,j):
    return ((H-C)*(1-x/t)-j*x/t-J(x)-K*x*(t-x)-f-p*t)/4
def mid(x,t,j):
    return ((H+C)*(1-x/t)+j*x/t-J(x))/2
def grad(x,t,K,A): return -A/t+lam*(J(x)-B)-K*(t-2*x)
def slope(x,t,K,A,free):
    return -lam**2*(J(x)-B)+2*K+((A/t**2-K)**2*t**3/(2*A*x) if free else 0)
def proof(speed,hint):
    K=kappa(speed);j=D('.0145');A=H-C+j
    # Root bracket by verified signs; all subdivision endpoints in integer units (1e-9 ms).
    l=max(10000000,hint*1000000-12000000);u=hint*1000000+12000000
    def g(i):
        x=num(i);return grad(x,clip(opt(x,K,A),cap),K,A)
    assert g(l)>0 and g(u)<0
    while u-l>2:
        m=(u+l)//2
        if g(m)>0:l=m
        else:assert g(m)<0;u=m
    root=box(l,u);t=clip(opt(root,K,A),cap)
    val=score(root,t,K,j)
    assert t-root>D('1.5') and val>0
    print('speed',speed,'x,T,weight3,threshold,radius (lower then upper)')
    for end in ['a','b']:say(*(getattr(z,end) for z in (root,t,root/t,mid(root,t,j),val)))
    # Certify local strict concavity, then exclude all other intervals.
    left=l-1000000;right=u+1000000
    x=box(left,right);t0=opt(x,K,A)
    assert t0<cap or t0>cap
    assert slope(x,clip(t0,cap),K,A,t0<cap)<0
    for short in [True,False]:
        j=D('.043') if short else D('.0145');A=H-C+j
        todo=[(10000000,48000000000)] if short else [(10000000,left),(right,48000000000)]
        count=0
        while todo:
            i,k=todo.pop();count+=1
            x=box(i,k)
            # relax to x<=T<=min(48,x+1.5) or x<=T<=48
            raw=opt(x,K,A)
            if raw.b<=x.a:continue
            t=positive(x,clip(raw,clip(cap,x+D('1.5')) if short else cap))
            if score(x,t,K,j).b<val.a:continue
            if not short and raw.a>x.b:
                derivative=grad(x,t,K,A)
                if (k<=left and derivative>0) or (i>=right and derivative<0):
                    edge=num(k if k<=left else i)
                    assert score(edge,clip(opt(edge,K,A),cap),K,j).b<val.a
                    continue
            assert k-i>1,(speed,i,k)
            m=(i+k)//2
            todo.extend([(i,m),(m,k)])
        print('short' if short else 'long',count)
    x=num((l+u)//2);t=clip(opt(x,K,A),cap)
    say(score(D(2),D(10),K,j).a,score(D(2),D(4),K,j).a)
for speed,hint in [('0',1680),('.02',1320),('.025',1267),('.05',1098),('.10',934),('.20',787)]:
    proof(speed,hint)

# Rounded practical programmes
for speed,a,t0,thr,eps in [('.025','1.264','19.280','.21134','.0901'),('.025','2','10','.18572','.079'),('.025','1.25','19','.211','.089')]:
    x=D(a);t=D(t0);j=D('.0145');delta=score(x,t,kappa(speed),j);M=mid(x,t,j)
    print('rounded',speed,a,t0)
    say(M.a,delta.a,(M-2*(delta-D(eps))).b,(M+2*(delta-D(eps))).a)
    assert abs(M-D(thr))<2*(delta-D(eps))


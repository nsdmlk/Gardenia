"""Enclose the initial absorption by interval arithmetic and the midpoint error bound in report.tex."""
from mpmath import iv as I
I.dps=55
pi=I.pi
r=I.mpf
N=64
M=1024
k=[(j+r('.5'))*pi for j in range(N)]
e=[(-1)**j/t for j,t in enumerate(k)]
heat=[I.exp(-t*t/900) for t in k]
tail=r(['-1e-19','1e-19'])
def coef(s):
    v=[2*l*h*(1 if s==1 else I.sin(t*(1-s))/(t*(1-s))) for t,l,h in zip(k,e,heat)]
    c=sum(v)+tail
    assert c>r('.9')
    return [b/c for b in v]
def mean(v):return sum(u*l for u,l in zip(v,e))+2*tail
target=2/pi
a=r('0.27631022814'); b=r('0.27631022816')
assert mean(coef(a))<target<mean(coef(b))
def mix(t):
    x=coef(0); y=coef(t)
    h=(target-mean(x))/(mean(y)-mean(x))
    assert 0<h<1
    return [(1-h)*u+h*v for u,v in zip(x,y)]
v=[mix(1),coef(r([a,b])),mix(r('0.7'))]
d=r('.01904')
A=[0]*3
for j in range(M):
    x=(r(j)+r('.5'))/M
    co=I.cos(pi*x)
    u=I.cos(pi*x/2)
    B=[u,2*co*u-u]
    for _ in range(2,N):
        B.append(2*co*B[-1]-B[-2])
    w=r('.03')/(d*I.sqrt(pi))*sum(I.exp(-((r('.03')*x+s*r('.019'))/d)**2) for s in [-1,1])
    for i,vec in enumerate(v):
        theta=(sum(t*z for t,z in zip(B,vec))+2*tail)/20
        A[i]+=w*(1-I.exp(-I.exp(8*theta)))/M
A=[z+r([-200,200])/(8*M*M) for z in A]
for name,z in zip(['mix','cap','third'],A):print(name,z)
assert A[1]<A[0]<A[2]

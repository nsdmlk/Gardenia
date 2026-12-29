from geo import *
def n(s): return D(str(s))
x=n(1.4);T=D(48);r=x/T;V=x*(T-x)/2
# movement in pp
def motion(t):
    return n(.0024)*(n(.085)+n(.0126)*(2*t+n(.02)))
assert 100*F*D('1.05')*D('.036')<D('2.4')
W=motion(x)
C=n(.00188)+n(.00219)+n(.000273)*V+W+n(.0000001)
H=min((1-r)*n(.46815)-n(.604)*E(-n(3.6)*x)-n(.00071)-n(.000093)*V-W,
      (1-r)*n(.49460)-E(-n(3.6)*x)-n(.00233)-n(.000409)*V-W)
out('Cmax,Hmin,threshold,sufficient radius',C.b,H.a,((C+H)/2).a,((H-C)/4).a)
# short x or large r static
assert n(.95)*(n(.506)*n(.75)+n(.048))/4<n(.102)
assert n(.95)*(n(.506)-n(.486)*E(-n(3.63)*n(.35))+n(.048))/4<n(.102)
assert n(.486)*n(.75)-n(.506)*E(-n(3.6)*n(.35))-n(.048)>0
# dynamic x>.35 T>4x
# main witness bound .46720*(1-r) plus r times late excess
late=n(.47434)*E(-n(3.6)*n(1.4))+n(.00916)*(E(-n(3.6)*n(1.4))+E(-n(3.6)*n(1.05)))
out('late upper',late.b)
assert late<n(.0042)
assert n(.463)>n(.00011)*48**2
def fun(x,T):
 return (n(.46720)-n(.463)*x/T-n(.46815)*E(-n(3.63)*x)+n(.03567)*E(-n(3.6)*x)+n(.00106)+2*motion(x)-n(.00011)*x*(T-x))/4
def df(x,T=48):
 return (-n(.463)/T+n(.46815)*n(3.63)*E(-n(3.63)*x)-n(.03567)*n(3.6)*E(-n(3.6)*x)+4*n(.0024)*n(.0126)-n(.00011)*(T-2*x))/4
todo=[(35000000,1200000000)];m=0
while todo:
 a,b=todo.pop();cell=D([a,b])/10**8
 d=df(cell)
 if d>0: val=fun(D(b)/10**8,48)
 elif d<0: val=fun(D(a)/10**8,48)
 elif b-a>2:
    c=(a+b)//2;todo.extend([(a,c),(c,b)]);continue
 else: val=fun(cell,48)
 m=max(m,val.b)
out('adversarial upper',m)
out('old schedule upper',fun(n(1.264),n(19.28)).b)
out('old optimal box',fun(box('1.264','1.265'),box('19.279','19.281')).b)
print('gap',float(m-((H-C)/4).a))

assert C+2*n(.1083)<n(.22991)<H-2*n(.1083)
assert m<n(.11145)
def maximum(i,j,t):
 stack=[(i,j)];result=0
 while stack:
    a,b=stack.pop();X=D([a,b])/10**7
    if df(X,t)>0:Y=D(b)/10**7
    elif df(X,t)<0:Y=D(a)/10**7
    elif b-a>2:
        g=(a+b)//2;stack.extend([(a,g),(g,b)]);continue
    else:Y=X
    result=max(result,fun(Y,t).b)
 return result
for l,r,t in [(3500000,50000000,19.5),(3500000,7800000,48),(25000000,120000000,48)]:
    s=maximum(l,r,n(t))
    out('exclusion',s)
    assert s<n(.1083)


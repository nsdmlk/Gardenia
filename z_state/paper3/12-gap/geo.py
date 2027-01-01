from mpmath import iv as I
I.dps=30
D=I.mpf
E=I.exp; pi=I.pi; sq=I.sqrt
def box(a,b): return D([str(a),str(b)])
def out(title,*args):print(title,*(round(float(x),10) for x in args))
u=D('.01650698516'); Z=D('.016539');F=1-E(-D(1))
def grad(d,b):
 w=box('8.25349','8.2695')
 a=c=e=f=g=0
 for s in [-1,1]:
    t=(w+s*b)/d;P=100*F*E(-t*t)/sq(pi)
    a+=P*2*t*(1-t*t)/d**2
    c-=s*P*(1-2*t*t)/d**2
    e-=P*2*t/d**2
    f-=P*t/d
    g+=s*P/d
 return a,c,e,f,g
def grid():
 m=0;neg=0;wide=0;V=D('.025')
 for i in range(112):
    for j in range(50):
        a,c,e,f,g=grad(box(128+i,129+i)/8,box(j,j+1)/10)
        assert a>0 and e<0
        cross=2*D('.001')*V*(abs(f)+abs(g))
        m=max(m,(D('1.05')*V**2*(a-c*c/e)+cross).b)
        n=(D('1.05')*V**2*(-e+c*c/a)+cross).b
        neg=max(neg,n)
        if i>=88:wide=max(wide,n)
 out('K cold, negative, negative d>=27',m,neg,wide)
 l=1;h=-1
 for j in range(96):
    t=box(j,j+1)/2
    for hot in [False,True]:
        d,b,v,y,A,p=(D(30),5-t*V,0,-V,D('.95'),0) if hot else (16+t*V,D('4.28')+t*D('.015'),V,D('.015'),D('1.05')-t*D('.001'),-D('.001'))
        a,c,e,f,g=grad(d,b)
        val=A*(a*v*v+2*c*v*y+e*y*y)+2*p*(f*v+g*y)
        if hot:h=max(h,val.b)
        else:l=min(l,val.a)
 out('witness curvature C,H',l,h)
 assert m<D(".000273") and neg<D(".000409") and wide<D(".000093") and l-h>D(".00022")
 return m,neg,wide,l,h
if __name__=='__main__':grid()


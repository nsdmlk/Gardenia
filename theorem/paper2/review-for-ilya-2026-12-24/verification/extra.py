from independent import *
import warnings
warnings.filterwarnings('ignore',category=DeprecationWarning)
for m in range(4,12):
    F,sign=field(m);t=F.unit
    W=data(out/f"cert{m}.json")
    u=[]
    for v in W["weights"]:
        y=F.zero
        for z in v:y=t*y+F(sp.Rational(z))
        u.append(y)
    if m in [4,5,6]:
        if m==4:w=[2,3*t-2,3*t-2,2,1,1,1,1]
        else:
            a=(2*t**2+1)/(2+3*t) if m==5 else (2*t**3+7*t**2-4)/(8+8*t-t**2)
            d=F(2)/t-a if m==5 else t*(a+2*t-1)/F(4)
            b=(2*d+2*t-t*a)/(1+t)
            w=[a,a,b,2*t-b,1,1,1,2*t-2*a,d,d]
            if m==6:
                i=(2+b+2*d-t*d)/(1+t);w+=[i,2*d+b-i]
        assert all(not (u[i]*w[0]-w[i]) for i in range(len(u)))
        print('manual exact agreement',m)
    p=sp.Poly(P[m],X)
    print('m',m,'positive',p.count_roots(0,sp.oo),'abs disc',sp.factorint(abs(int(p.discriminant()))) if m<8 else '-')
    if 6<=m<=9:
        for typ in [[5],[1,1,1,2]]:
            for r in sp.primerange(2,500):
                if p.LC()%r==0 or p.discriminant()%r==0:continue
                if sorted(f.degree() for f,k in sp.factor_list(sp.Poly(P[m],X,modulus=r))[1])==typ:
                    print(typ,r);break
            else:raise ValueError(typ)
    if m>=8:
        n,hard,ring,free=masks(m)
        best=data(S/f'best{m}.json'); expected=edges(W['bits'],n,ring)
        assert all((v if a==1 else v[::-1]) in expected for v,a in zip(free,best['orient'],strict=True))
        print('same tournament as best file',m)
d=json.loads((S/'unresolved_7.json').read_text(),parse_float=Q)
w=d['x'];n,H,ring,free=masks(7)
assert list(map(tuple,d['free']))==free
E=ring|{e if z==1 else e[::-1] for e,z in zip(free,d['state'],strict=True)}
short=[];longer=[]
for b in range(1,n,2):
    c=(b+1)%n; s=w[:];s[b]=s[c]=0
    def paths(v,seq,val,k):
        if v==b:yield val/(w[b]+w[c]),k,seq;return
        for j in range(n):
            if j not in seq and (v,j) in E:
                cost=0 if (v,j) in H else s[v]+s[j]
                if k+int((v,j) not in H)<=3:yield from paths(j,seq+[j],val+cost,k+int((v,j) not in H))
    l=list(paths(c,[c],0,0))
    short.extend(x for x in l if x[1]<=2)
    longer.extend(l)
assert min(short)[0]>Q('1.435') and min(longer)[0]<Q('1.410')
print('k=7 min <=2 paid',min(short),'min <=3 paid',min(longer))


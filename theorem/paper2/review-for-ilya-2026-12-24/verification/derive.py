import independent as I
from independent import *
def active(m):
 n,h,r,f=masks(m)
 u=data(out/'rational_m11.json') if m==11 else witness(m)
 bits=u['bits'] if m==11 else u[0]
 E=edges(bits,n,r)
 w=u['weights'] if m==11 else [int(10**10*float(x)) for x in data(S/f'witness{m}.json')['u']] 
 y=Q(1439602063 if m==11 else 1439583049,10**9)
 ans={}
 for b in range(1,n,2):
    c=(b+1)%n; s=w[:];s[b]=s[c]=0
    lim=(y+Q(1,10**6))*(w[b]+w[c])
    def dfs(seq,length):
        i=seq[-1]
        if i==b:
            if abs(length-y*(w[b]+w[c]))<=Q(1,10**6)*(w[b]+w[c]):
                a,v=coeff([b]+seq,n,E,h);ans[(tuple(a),tuple(v))]=seq
            return
        for j in range(n):
            if (i,j) in E and j not in seq:
                d=length+(0 if (i,j) in h else s[i]+s[j])
                if d<=lim:dfs(seq+[j],d)
    dfs([c],0)
 M=sp.Matrix([[a-X*b for a,b in zip(u,v)] for u,v in ans])
 piv=M.subs(X,3).T.rref()[1]
 print(m,M.shape,len(piv))
 if len(piv)>=n:
    p=M[list(piv),:].det(method='domain-ge')
    print(sp.factor(p))
    for f,k in sp.factor_list(p)[1]:
        if abs(f.subs(X,float(y)))<0.0001:
            I.P[m]=f;I.digits[m]=1439602 if m==11 else 1439583
            print(f,sp.nroots(f,n=20))
            F,sign=field(m)
            R=algebra(list(ans),F)
            print('active nullity',len(kernel(R,F)))
            if m==11:
                (out/'witness11.json').write_text(json.dumps({'bits':bits,'paths':list(ans.values())}))
                I.witness=lambda z:(bits,list(ans.values()))
                I.lower(11)
for m in [10,11]:active(m)

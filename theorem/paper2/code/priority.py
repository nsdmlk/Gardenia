from itertools import combinations,product
def closure(n,a):
    for k in range(n):
        for i in range(n):
            for j in range(n):
                a[i][j]=min(a[i][j],a[i][k]+a[k][j])
    return a
def cycle(n,d,threshold,hard):
    R=[[int(d[j][i]>threshold or (i,j) in hard) for j in range(n)] for i in range(n)]
    for k in range(n):
        for i in range(n):
            if R[i][k]:
                for j in range(n):R[i][j]|=R[k][j]
    return any(R[i][i] for i in range(n))
for n in range(3,6):
    pairs=list(combinations(range(n),2))
    total=one=0
    for sign in product(range(3),repeat=len(pairs)):
        hard=set()
        a=[[0 if i==j else 99 for j in range(n)] for i in range(n)]
        for (i,j),v in zip(pairs,sign):
            if v==1:i,j=j,i
            if v==2: hard.add((i,j))
            a[i][j]=int(v!=2)
        # Only paths i -> t <= r -> j with actual endpoint arcs,
        # or direct admissible comparisons. <= is mandatory reachability.
        H=[row[:] for row in a]
        closure(n,H)
        reach=[[{j for j in range(n) if H[i][j]==0},{j for j in range(n) if a[i][j]<=1}] for i in range(n)]
        for i in range(n):
            for t in reach[i][1]:
                for r in reach[t][0]:
                    for j in reach[r][1]:
                        if i!=t and r!=j:a[i][j]=min(a[i][j],2)
        assert not cycle(n,a,2,hard)
        one+=cycle(n,a,1,hard)
        total+=1
    print(n,total,one)

from itertools import combinations,combinations_with_replacement,product
def loss(rows):
    return max([0]+[max(x-y for x,y in zip(a,b)) for a,b in combinations(rows,2)])
def pair(a,b):
    return min(loss([a,b]),loss([b,a]))
def greedy(x,y):
    order=[]
    while x and y:
        if loss([x[0],y[0]])<=loss([y[0],x[0]]):
            order.append(x[0]);x=x[1:]
        else:
            order.append(y[0]);y=y[1:]
    return order+x+y
n=0
for d in [2,3]:
    chains=[list(zip(*z)) for z in product(combinations_with_replacement(range(3),2),repeat=d)]
    for x,y in product(chains,repeat=2):
        bound=max(pair(i,j) for i in x for j in y)
        assert loss(greedy(x,y))==bound
        n+=1
print(n)
from itertools import permutations
r=[(2,1,0),(0,2,1),(1,0,2)]
print(max(pair(*v) for v in combinations(r,2))/2,min(loss(v) for v in permutations(r))/2)

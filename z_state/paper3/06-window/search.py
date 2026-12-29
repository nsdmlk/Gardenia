import numpy as np,pandas as pd,itertools,subprocess
def get(cases,n,dt):
    data=''.join(' '.join(map(str,a))+'\n' for a in cases)
    result=subprocess.run(['./solver',str(n),str(dt)],input=data,capture_output=True,text=True,check=True)
    return np.fromstring(result.stdout,sep=' ').reshape(-1,2)
def scan(grid,n,dt):
    args=[]
    for p,L,c,m in grid:
        for prof,e in [(0,0),(0,.01),(0,.015),(0,.02),(0,.03),(0,.05),(1,0),(1,-.01),(1,-.015),(1,-.02),(1,-.03),(1,-.05),(2,0),(2,-.01),(2,-.015),(2,-.02),(2,-.03),(2,-.05),(3,0),(3,-.05)]:
            args.append((p*(1+e),L,c,m,prof))
    x=get(args,n,dt).reshape(len(grid),20,2)
    z=pd.DataFrame(grid,columns=['p','L','chi','mode'])
    for i,k in enumerate(['cold','cos','tent']):
        for j,e in enumerate([0,1,1.5,2,3,5]):
            z[k+str(e)]=x[:,6*i+j,0]
            if i:z[k+'radius'+str(e)]=(x[:,6*i+j,0]-x[:,j,0])/2
    z['high5']=(x[:,19,0]-x[:,5,0])/2
    z['peak']=x[:,:18,1].max(axis=1)
    return z
if __name__=='__main__':
    grid=list(itertools.product([.05,.1,.25,.5,1,1.5,1.9,1.98],[1,5,10,20,30,40,50,60,80,100,120,150,180,200,250,300,400,500,700,1000,1500,2000,3000,5000],[.1],[2]))
    z=scan(grid,48,2)
    z.to_csv('grid.csv',index=False)


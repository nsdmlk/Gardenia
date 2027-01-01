from search import *
def refine():
 grid=[(1.98,L,.1,2) for L in range(10,221,2)]
 a=scan(grid,88,.6)
 a.to_csv('refine.csv',index=False)
 best=[int(a.loc[a[k].idxmax(),'L']) for k in ['cosradius1','tentradius1','tentradius1.5','high5']]
 print(best,flush=True)
 grid=list(itertools.product([1.98],sorted(set(best+[1,100,160,500])),[.1],[0,1,2]))+[(.1,100,.1,2)]+[(1.98,l,c,2) for l in best[:2] for c in [.2,.5,1.]]
 b=scan(grid,128,.25)
 b.to_csv('check.csv',index=False)
 b=scan([(1.98,l,.1,2) for l in best],256,.125)
 b.to_csv('fine.csv',index=False)
if __name__=='__main__':refine()


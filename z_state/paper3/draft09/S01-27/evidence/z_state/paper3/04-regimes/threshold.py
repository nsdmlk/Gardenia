"""Lower peak required for a single forecast, several families and upper peak 5%."""
from scan import *
from scipy.optimize import brentq
def threshold(w,c,p,o,nx,N,family):
    x=(np.arange(nx)+.5)/nx
    profiles,s=modes(w*.001,c,x)
    if family=='cos':low=upper=np.cos(np.pi*x/2)
    else:
        low=profiles[2]/.05
        upper=profiles[1 if family=='all' else 9]/.05
        if family=='slope':assert s>0.
    def gain(a,func=low):
        return scan(w,c,[(p,o)],nx,N,extra=lambda _:a*func[None,:])[-1][0,0]
    hot=gain(.05,upper)
    def root(limit):
        if gain(0)>=limit:return 0.
        if gain(.05)<limit:return 'infeasible'
        return 100*brentq(lambda a:gain(a)-limit,0,.05,xtol=1.e-10)
    return dict(family=family,W_mm=w,chi=c,power=p,offset_mm=o,nx=nx,N=N,hot_nm=hot,
                low_for_5pct=root(hot*19/21),low_for_1um=root(hot-1000))
if __name__=="__main__":
    rows=[]
    for args in [(100,.2,.3,0),(100,.2,.3,5),(100,.2,.3,10),(100,.3,.3,0),(124.7,.2,.25,0),(124.7,ref,1,0)]:
        for n,N,family in [(n,N,f) for n,N in [(96,500),(160,1000)] for f in ["cos","all","slope"]]:
            row=threshold(*args,n,N,family)
            rows.append(row)
            print(row,flush=True)
    write("threshold.csv",rows)

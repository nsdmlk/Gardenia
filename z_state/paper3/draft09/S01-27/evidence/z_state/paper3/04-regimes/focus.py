from scan import *
def local(mm,chi,settings,nx=96,N=500):
    def make(x):
        c=np.cos(x*np.pi/2)
        return np.array([.001*c,.005*c,.01*c,.05*c])
    v=scan(mm,chi,settings,nx,N,extra=make)[-1]
    w=scan(mm,chi,settings,nx,N)[-len(settings):]
    data=[]
    for (p,o),g,r in zip(settings,v,w):
        row={k:r[k] for k in ['W_mm','chi','power','offset_mm','max_theta_pct','width_pct','width_nm','peak_pct','peak_nm','mean_outer_pct','mean_outer_nm','slope_width_pct','slope_width_nm']}
        row['grad']=.05*np.pi/(.001*mm)*np.exp(.01/r['tau_ms'])
        row['hot_nm']=g[-1]
        for j,label in enumerate(['a','b','c']):
            row[label+'_nm']=g[-1]-g[j]
            row[label+'_pct']=100*(g[-1]-g[j])/(g[-1]+g[j])
        data.append(row)
    return data
if __name__=="__main__":
    data=[]
    for mm in [95,100,105,110,115,120,124.7,130,135,140,145,150]:
        for chi in [.15,.2,.25,.3,.35,.4,.45,.5,.55,.6]:
            data.extend(local(mm,chi,list(product([.25,.3,.35,.4,.45,.5,.55,.6,.65,.7],[0,5,10]))))
        print(mm,len(data),flush=True)
    write('focus.csv',data)

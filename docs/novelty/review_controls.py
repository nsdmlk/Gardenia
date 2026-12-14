"""Independent closed-form forward benchmark and physical effect audit."""
from review_milp import V,root,data,csv,np
def impact(v):
    a=v.reshape(2,10,3,2)
    g=a[...,0]-a[...,1]
    delta=g[1]-g[0]
    return [g.min(),np.diff(g,axis=1).min(),np.diff(g,axis=2).min(),
            np.sqrt(np.mean(delta**2)),abs(delta).max(),100*(abs(delta)/g[0]).max(),delta[:,-1].max()]
with (root/'corrections.csv').open() as fp:cases=list(csv.DictReader(fp))
with (root/'impact.csv').open('w',newline='') as fp:
    out=csv.writer(fp)
    out.writerow('case max_edit_ms min_gap_ms min_width_step_ms min_offset_step_ms delay_rms_ms delay_max_ms delay_max_pct max_signed_2cm_ms'.split())
    widths=sorted(set(float(row['w0_m']) for row in data))
    for name in ['published']+sorted(set(row['case'] for row in cases)):
        v=V.copy()
        for row in cases:
            if row['case']!=name:continue
            i=10*(row['series']=='Y')+widths.index(float(row['W0_m']))
            j=2*int(row['channel'][1])+(row['channel'][0]=='B')
            assert v[i,j]==float(row['original_ms'])
            v[i,j]=float(row['corrected_ms'])
        if name!='published':
            v[10:]-=float(next(row['clock_ms'] for row in cases if row['case']==name))
            ordered=v[np.argsort(v.sum(1))]
            assert np.diff(ordered,axis=0).min()>=0
            v[10:]+=float(next(row['clock_ms'] for row in cases if row['case']==name))
        out.writerow([name,abs(v-V).max(),*impact(v)])

# Order test at allowance e per time. Free clock after removing all open forbidden intervals.
def test(x,y,e):
    diff=y[:,None]-x[None,:]
    lo=diff.min(2).ravel()+2*e
    hi=diff.max(2).ravel()-2*e
    fixed=((lo<0)&(hi>0)).any()
    end=0.
    for i in np.argsort(lo):
        if lo[i]>=end:break
        end=max(end,hi[i])
    return fixed,end>2000
assert test(V[:10],V[10:],51.74)[1] and not test(V[:10],V[10:],51.75)[1]
rng=np.random.default_rng(140126)
names=['clean','clock','gain','memory','channel_bias','noise','hidden_memory']
hits=np.zeros((len(names),4),int)
N=2000
for _ in range(N):
    W=np.linspace(.105,.205,10)[:,None]
    U=W+rng.uniform(.003,.009)
    k=rng.uniform(.003,.015,6)
    h=rng.uniform(.01,.06,6)
    # Exact time to zero for -dW/dt = g*k + h*W
    def T(w,g=1):return 1000*np.log1p(h*w/(g*k))/h
    x=np.rint(T(W))
    y=T(U)
    pert=[y,y+1000,T(U,.95),T(U,rng.uniform(.94,1.06,6)),
          y+rng.uniform(-400,400,6),y+rng.normal(0,30,y.shape),
          T(U+rng.uniform(-.001,.001,6))]
    for j,z in enumerate(pert):
        obs=np.rint(z)
        hits[j]+=np.array([*test(x,obs,.5),*test(x,obs,51.74)])
assert not hits[0].any() and not hits[1,1] and not hits[-1].any()
with (root/'controls.csv').open('w',newline='') as fp:
    out=csv.writer(fp)
    out.writerow('family N fixed_violation free_violation fixed_gt51_74 free_gt51_74'.split())
    for name,row in zip(names,hits):out.writerow([name,N,*row])

from solve import *
for n in [32,64,128]:
 for method in ['FV','FE']:
    g=pair(n,method,.0001,sweep=0)
    assert g<-.001
    assert pair(n,method,.001,sweep=0)>.01
    # fixed flux through the layer, normalized domain, T(0)=1, T(1)=0
    k=np.where(np.arange(n)<3*n//4,.1,.0001)
    flux=1/(.75/.1+.25/.0001)
    z=np.arange(n+1)/n if method=='FE' else (np.arange(n)+.5)/n
    val=1-flux*(np.minimum(z,.75)/.1+np.maximum(z-.75,0)/.0001)
    face=k if method=='FE' else 2*k[1:]*k[:-1]/(k[1:]+k[:-1])
    assert np.max(abs(-n*face*np.diff(val)/flux-1))<1e-9

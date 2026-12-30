import cert
from runpy import run_module
cert.N=100
cert.M=[cert.moments(i) for i in range(cert.N)]
cert.kernel.cache_clear()
cert.heats.cache_clear()
for offset in (3,12,21):
    best=-1
    for d,b0 in cert.product(cert.Ds,cert.Bs[:3]):
        data=cert.geom(cert.scaled(d),cert.scaled(b0),offset,offset+9)
        for g in cert.Gs:
            result=cert.score(data,g)
            best=max(best,result.b)
    candidate=cert.score(cert.geom(cert.scaled(cert.Ds[1]),cert.scaled((3980,5000)),offset,offset+9),cert.Gs[4],True)
    print('100 modes',offset,float(best),float(candidate.a),flush=True)
    assert best<cert.D('.009878') and candidate>cert.D('.009925')
run_module('upper',run_name='__main__')

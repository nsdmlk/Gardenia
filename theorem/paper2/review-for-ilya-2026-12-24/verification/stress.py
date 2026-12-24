"""Negative controls and exact interval checks. No external dependencies."""
import json, tempfile
from pathlib import Path
from fractions import Fraction as Q
import standalone
if not __debug__:raise RuntimeError('Assertions needed')
def reject(m,obj):
    with tempfile.TemporaryDirectory() as temp:
        (Path(temp)/f'cert{m}.json').write_text(json.dumps(obj))
        try:standalone.run(m,Path(temp))
        except ValueError:return
        raise AssertionError("Corruption went undetected")
for m in range(4,12):
    path=Path(__file__).with_name(f'cert{m}.json')
    for test in ('edge','path','weight','dual','interval'):
        z=json.loads(path.read_text())
        if test=='edge':z['bits'][0]='0'+z['bits'][0][1:]
        if test=='path':z['dual_paths'][0][0]=z['dual_paths'][0][-1]
        if test=='weight':z['weights'][0]=['-1']
        if test=='dual':z['dual_weights'][0][-1]=str(Q(z['dual_weights'][0][-1])+1)
        if test=='interval':z['millionths']+=2
        reject(m,z)
print('40/40 negative controls rejected')
def beta(x,m):
    b=x
    for _ in range(m-3):
        b=min(x,max(x-(3-b)/x,x*x-1-x*(2-b)))
        if b+x<2:return False
    return True
def closed(x,m):
    c=2*x*x-3*x-1
    return (x**((m-4)//2)*c-2*(x-2) if m%2==0 else x**((m-3)//2)*c-(x-2)*(x+1))
for m in range(4,101):
    a=Q(149,100);b=Q(179,100)
    for _ in range(50):
        t=(a+b)/2
        if closed(t,m)>=0:b=t
        else:a=t
    assert not beta(a,m) and beta(b,m),(m,float(a),float(b))
print('Gamma_m: 97 pairs of exact tests on either side of the root OK')
def phi(t,n):
    r=max(0,(n-2)//2);ell=n-1-2*r
    return (1+1/t)**r*(1/t+Q(3,4)-t)-(Q(3,2)-t)*(1-ell/(2*(t+1)))
def profile(t,n):
    r=max(0,(n-2)//2);ell=n-1-2*r
    L=1+1/t;h=t-1;D=(Q(3,2)-t)/(t+1)
    f=[h+(Q(1,2)-ell*D/2-h)/L**j for j in range(r,-1,-1)]
    f.extend([f[-1]+j*D for j in range(1,ell+1)])
    f.extend(1-z for z in f[:r][::-1])
    assert len(f)==n and f[0]<=1/t-Q(1,4) and f[0]>=Q(1,3)
    for a,b in zip(f,f[1:]):
        assert 0<=b-a<=D and t*(b-a)<=min(a-h,1-b-h)
    return f
last=0
for n in range(1,65):
    a=Q(4,3);b=Q(3,2)
    for _ in range(55):
        t=(a+b)/2
        if phi(t,n)>=0:a=t
        else:b=t
    assert phi(a,n)>=0>phi(b,n) and a>last
    last=a;profile(a,n)
    if n in [1,2,3,4,8,16,32,64]:print('sector',n,float(a),float(b))
print('64 sector brackets and profiles OK')


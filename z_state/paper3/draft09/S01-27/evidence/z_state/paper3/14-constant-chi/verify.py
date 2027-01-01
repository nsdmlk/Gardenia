from witness import *
def tests():
 grid()
 for lo,hi in [(.01,.4),(.01,.12),(.02,.12),(.05,.12),(.08,.12),(.1,.1),(.4,.4)]:
    breaks=sorted(set([lo,hi]+[y for y in [.012,.02,.05,.08,.12] if lo<y<hi]))
    if lo==hi:breaks.append(hi)
    for x,extra in [(1.4,False),(6,True),(6,False)]:
        bound=[cert(x,a,b,extra) for a,b in zip(breaks,breaks[1:])]
        c=max(y[0] for y in bound);h=min(y[1] for y in bound)
        print('scenario',lo,hi,x,extra,*[round(float(y.mid),9) for y in [c,h,(c+h)/2,(h-c)/4]])
        if lo==.01 and hi==.4:
            th,eps=(D('.087'),D('.0329')) if x==1.4 else (D('.178'),D('.065'))
            assert c+2*eps<th<h-2*eps
        if lo==.08 and hi==.12 and x==1.4:
            assert c+2*D('.103')<D('.2273')<h-2*D('.103')
 for n in [30,60,120]:
    for chi,path in [(.0004,'static'),(.0004,'sweep'),(.01,'static'),(.05,'static'),(.1,'static'),(.4,'static')]:
        hot=signal(chi,True,path,n);cold=signal(chi,False,path,n)
        print(n,chi,path,show(hot),show(cold),show((hot-cold)/4))
        if chi==.0004:
            if path=='static':assert hot>cold
            else:assert hot<cold
        if chi==.01:assert 0<(hot-cold)/4<D('.04403')
        if chi==.05:assert 0<(hot-cold)/4<D('.10536')
        if chi==.4:assert 0<(hot-cold)/4<D('.10776')
    target=signal(.1,False,'static',n)
    assert signal(.0004,True,'static',n)<target<signal(.00065,True,'static',n)
    c4=signal(.1,False,'static',n,True)
    h4=min(signal((str(i/1e6),str((i+25)/1e6)),True,'static',n,True).a for i in range(400,650,25))
    print('extra',n,float(c4.b),float(h4))
    assert c4<D('.00110')<D('.00165')<h4
 print('OK')
if __name__=='__main__':tests()

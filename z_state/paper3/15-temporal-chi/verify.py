from witness import *
for x in [1.4,6]:
 for lo,hi,dark in [(.01,.4,None),(.005,.4,None),(.002,.4,None),(.08,.12,None),(.0001,.4,'.01')]:
    for h,c in [('.009','.00002'),('.0072','.0001'),('.0045','.0002')]:
        y,z=cert(x,lo,hi,h,c,dark)
        print(x,lo,dark,h,*[round(float(t.mid),7) for t in [y,z,(y+z)/2,(z-y)/4]])
 for n in [30,60,120]:
    for chi in [.0001,.001,.01]:
        gap=signal(chi,True,'static',n,str(x/1000))-signal(chi,False,'static',n,str(x/1000))
        print(x,n,chi,show(gap))
        if chi==.0001:assert gap<0
        else:assert gap>0
grid()
# One auxiliary scalar, normalized integral at x just before the pulse
coldcap=(D('.0001')+pmax*q*L*(F+D('.03'))/(D('.016')*sq(pi)))
for x,dark,threshold,cut,err in [('1.4','.012','.0814','.00115','.0009'),('6','.006','.1088','.00064','.0004')]:
    c,h=cert(x,.0001,.4,'.0072','.0001',dark)
    assert c+D('.04')<D(threshold)<h-D('.04')
    hotfloor=2/pi*D('.0072')*E(-rate(D('.4'),u)*D('.01')-rate(D(dark),u)*(D(x)-D('.01')))
    print('hybrid',x,float(coldcap.b),float(hotfloor.a))
    assert coldcap+D(err)<D(cut)<hotfloor-D(err)
for x,th,e in [(1.4,'.07146','.0185'),(6,'.13898','.0394')]:
    c,h=cert(x,.01,.4,'.0072','.0001')
    assert c+2*D(e)<D(th)<h-2*D(e)
assert 3*L*pmax*q/(D('.016')*sq(pi))+D('.009')<D('.01')

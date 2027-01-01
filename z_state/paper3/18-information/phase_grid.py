from verify import phase,modes
for n in (32,64,128,256):
    m=modes(.1,.004,.0001,n)
    print(n,phase(m,4800,3),phase(m,4465,3)[-1])
    assert phase(m,4800,3)[-1]<.041 and phase(m,4465,3)[-1]<.05

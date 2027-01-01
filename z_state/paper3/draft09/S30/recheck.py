"""Second implementation of the four integral inequalities.
Interval evaluations in original SI coordinates with nonuniform partition
endpoints different from the integer verifier. No imports from cells.py."""
import mpmath as mp
I=mp.iv;I.dps=30; D=I.mpf
d=D('.01904');rs=D('1.9')/I.sqrt(6)
B=1-I.exp(-D(1))
def factor(w):
 y=w/d
 k=rs**2/D('1021.7582426484306')*16*4*D('.0000001')*I.pi**D('1.5')*d*110200/(D('5.51')*rs/D('9.3'))/w**2
 return k*(D('.07')*y*y+(D('.34')-D('.07')*y*y)*D('.3')*y)*w/(d*I.sqrt(I.pi))
def H(a,x,e,b):
 r=a*x;h=max(r,a-e)
 def part(l,u):
  return (u-l)*(u+l)*(D('.5')-b*(l*l+u*u)/(12*d*d))
 return 40*part(h,a)+10*part(r,h)
def gain(t):return (1-I.exp(-I.exp(8*t)))/B
def mom(t):return (1+t)*I.sqrt(1+t)
def verify():
 # uniform width bins, cosine spacing for radial bins
 n=97;N=36
 X=[(1-I.cos(I.pi*j/n))/2 for j in range(n+1)]
 X[0]=D(0);X[-1]=D(1)
 results=[]
 for j in range(N):
  w=D('.015')+D('.0036')*j/N;v=w+D('.0036')/N
  f=factor(w)
  vals=[D(0) for _ in range(4)]
  for l,r in zip(X,X[1:]):
   g=f*I.exp(-(v*r/(2*d))**2)
   H0=H(w/2,r,D('.002063'),D(1))
   z=263*H(v/2,l,D('.002064'),D('.88'))
   P=g*gain(z);M=mom(z)
   for i,c in enumerate([0,80,120,145]):
    h=c*H0;L=D(20+[0,2,3,4][i])/1000
    vals[i]+=(r-l)*min((P-L*M).a,(g*gain(h)-L*mom(h)).a)
  results.append(vals)
 for row in zip(*results):
  z=min(v.a for v in row);print('minimum lower bound (m/s)',z,flush=True);assert z>0
 print('PASS')
if __name__=='__main__':verify()

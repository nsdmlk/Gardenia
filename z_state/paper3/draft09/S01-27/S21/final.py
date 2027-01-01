from upper import *
from lower import test
assert D('1.21')*E(-15200*D('.001'))<D('1e-6')
assert K(u)*pp*10*us*beta(Z)/F*15200*10*us<D('110e-9')
for t,z,i,j in [(85,'.0165112','4040.9','4079.4'),(120,'.0165127','5590.4','5633.5')]:
 c,b,x,y=test(z,t)
 assert c+D('.1')<D(i)<D(j)<b-D('.111')
 assert Uhi+D(j)*D('1e-9')*E(D('.41')*D('.004'))<D(z)
 assert x<D('29.213') and y>D('30.169')
 assert x+D('.10')+D('1.65')*D('.225')<D('29.69')<y-D('.10')-D('1.65')*D('.225')
 print('certified nm',i,j)
print('PASS')

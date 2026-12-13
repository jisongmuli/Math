from fractions import Fraction as F
d=lambda x:F(str(x))
e=d(.00005); b=350; L=10**9-2
a=((2-e)/(1-e)**2*L+2/d(.000025)/(1-e)**2)/(L-b)
print(float(a))
assert a<d(2.001)
assert (1-d(.989)**2)/(d(.011)-e)<2
for i,(U,A,v,t,g,w) in enumerate([('.012','.688','.0714','.701','.04717',128),(128,'.522','.0717','.536','.13146',46),(46,'.342','.0720','.357','.29234',21),(21,'.254','.0716','.270','.019839',13),('4.3','.155','.0724','.172','.003613',85),('2.7','.138','.0726','.155','.002462',175)]):
 U=d(U)*(1 if i==0 else e); A,v,t,g=map(d,(A,v,t,g))
 assert (A-v)**2>4*d(2.814)**2*U and v>d(2.001)*e*(2*b+1)
 assert (d(.997)-A)**2>4*d(1.40671)**2*U
 assert t>=1-(d(.989)-A)*(1-F(2,b)-d(2.001)*e)
 if i<3:
  G=(1-t-F(6,b))**2/(1+t-F(6,b))
  print(i,float(G),float(d(6.003)/g)); assert G>g and d(6.003)/g<w
 else:
  l=t
  for _ in range(2):l=(U/d(.149)+d(8.004)*e+A*l)/(2*(d(.85)-A))
  assert l<g
  G=lambda j: 1-t-F(14,b)-2*j*g if i<5 else 1-d(16.4)/b-d(2.001)*e-(1+2*j)*g
  res=d(4.002)/(w*G(1))+d(2.001)/(w*w*G(1))+sum(d(2.001)/G(j)*(F(1,(j-1)**2)-F(1,j*j))for j in range(2,w+1))
  print(i,float(l),float(G(w)),float(res)); assert G(w)>d([.17418,.17378,.08888][i-3]) and res<d([3.9,2.664,2.159][i-3])

from fractions import Fraction as F
from math import isqrt
d=lambda x:F(str(x))
N=10**24
lo=lambda x:F(isqrt(int(x*N*N)),N)
hi=lambda x:lo(x)+F(1,N)
a=d(.03984); A=d(.112); C=d(.047); b=d(.9679); h=C-a; U=d(.0000972); R=1-d(.000045); de=hi(4*U)
sigma=b-(10*C+4*A+a)
assert de<d(.01971802) and sigma==d(.01006) and d(1.25)*de<d(.03)
for c,w,p,p2,m0,t in [(1,0,.004397,.003614,.01005,[.014789,.016496,.016097,.011792,.016189,.015755]),(1.05,.25,.004556,.003952,.007966,[.015282,.016458,.016344,.010666,.016049,.015685]),(hi(5)/2,.46,.004801,.00451,.006052,[.015953,.016715,.016679,.009938,.016304,.015992])]:
 c,w,p,p2,m0=map(d,(c,w,p,p2,m0))
 z=c*de; Z=z-F(1,10**20); G=2*z+de; Up=(1-w)*U
 assert a>z and b+z+de/2<d(.999805)<R and 2*a+6*z<d(.211953)<2*A and a+5*z+C<d(.197068)<2*A
 assert 2*A+C+z<d(.3) and 18*C<b and 4*A+a<b
 m=2*(hi(h*h+Up)-h); assert m<m0
 Q=lambda x:(hi(x*x+16*U)-x)/2
 ps=[F(4,8),F(2,8),F(1,8),F(1,8)]
 P1=sum(r/2*(Q(2*A-C-a-(i+1)*z)+Q(2*A-C-a-i*z))for i,r in enumerate(ps,1))
 P2=sum(r*Q(2*A-2*a-(j+2)*z)for j,r in enumerate(ps,1)if j>1)
 assert P1<p and P2<p2<p
 v=[G/4,max(z+de,2*z+m)/3,max((2*a+G-sigma)/8,(2*a+G)/9,G/8),z/8+Up/Z+p,z/4+Up/(2*Z)+2*p,(z+z/8+Up/Z+p)/2]
 print([float(i)for i in (P1,P2,m,*v,a-max(v))])
 assert all(x<d(y) for x,y in zip(v,t)) and a-max(v)>d(.02312)
assert d(.02312)*(F(1,256)-F(2,10**9))>d(2.001)*d(.000045)

# The two integer-scale consequences use only the respective coefficient.
for coeff in ("4.156","3.998"):
 raw=(F(coeff)/F(".000045"))**2
 k=-(-raw.numerator//raw.denominator)
 assert (k-1)*F(".000045")**2<F(coeff)**2<=k*F(".000045")**2
 assert F(".03985")-F(1,k)>F(".03984")>F(10,256)
 assert 400*55*(F(".000045")+F(1,k))*k/(k-1)<F(".99221")
 print(coeff,k)
print("Independent sparse inequalities and chain thresholds PASS")


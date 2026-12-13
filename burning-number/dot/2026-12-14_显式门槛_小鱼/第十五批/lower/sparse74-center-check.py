"""Rational central-group certificate; nothing about forests or small groups is inferred here."""
from fractions import Fraction as F
def v(*z):return list(map(F,z))
a,x,y,L0,b,cap,lt,g=v('.05599','.047','.05104','.01150','12.45','.042','2.57','1.225')
assert y*y>4*(F('2.17')*F('.0003')+F('.00000001'))
assert 2*a>(F('3.86')-lt)*y and (2*a-(F('3.86')-lt)*y)**2>F('.7975')*y*y
assert 4*b*L0>F('.756')**2 and cap>y*F('.756')
assert 4*F('.756')>lt
def qlo(p,q,r,u):
 z=min(u,max(0,-q/(2*p))) if p else u
 return p*z*z+q*z+r
assert qlo(14*b,-lt,14*L0-2*a,y)>0 and 14*cap>2*a+lt*y
H=lambda t:2*a+6*t
B=lambda t:1-g*t
assert 4*H(x)+4*a<2*B(x)
assert 4*H(y)+2*a<2*B(y)
assert 2*H(y)+(4*a+6*y)+4*a<2*B(y)
for d,G,cut in [(x,F('8.6'),F('.03177')),(y,F(6),F('.12066'))]:
 vals=[]
 for j in range(3,14):
  m=j-3; S=m*(j+4)//2
  c0=1-(7+2*m)*a
  slope=g+G+lt*m
  vals.append(min(qlo(S*b,-slope,c0+S*L0,d), c0+S*cap-slope*d))
 print('G coeff',float(G),'min',min(vals),float(min(vals)), 'b=',vals.index(min(vals))+3)
 assert min(vals)>cut
print('PASS')

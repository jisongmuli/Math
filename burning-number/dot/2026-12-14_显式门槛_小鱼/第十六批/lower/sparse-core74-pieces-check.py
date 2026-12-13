"""Exact checks for sparse-core74-pieces.md."""
from fractions import Fraction as F
def v(*z):return list(map(F,z))
a,x,y,L0,b,cap,lt,g=v('.05599','.047','.05104','.0108','13.3','.042','2.57','1.225')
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
for d,G,cut in [(x,F('8.6'),F('.04237')),(y,F(6),F('.10951'))]:
 vals=[]
 for j in range(3,14):
  m=j-3; S=m*(j+4)//2
  c0=1-(7+2*m)*a
  slope=g+G+lt*m
  vals.append(min(qlo(S*b,-slope,c0+S*L0,d), c0+S*cap-slope*d))
 print('G coeff',float(G),'min',min(vals),float(min(vals)), 'b=',vals.index(min(vals))+3)
 assert min(vals)>cut
print('PASS')

q,u,t0,r0,C=v('.00060015','.000651','.01334','.976','.056')
N=F('.00008001')
assert (1-F('.000300'))/74-2*N>t0
assert q/(a-cap)<F('.043')
assert a-cap>16*u
assert 4*L0*b>F('.756')**2 and L0/F('.047')+b*F('.047')>F('.82')
assert b*F('.047')**2>L0 and cap>F('.82')*y
assert (1-(1-q)*r0*r0)/(1-r0)<2
assert F('.475')+F('.875')-2*C-2*(F('.875')-F('.6405'))**2/F('.4')>F('.963')
assert F('1.225')+F('.42')<2*(r0-C) and F('1.225')+2<4*(r0-C)
for t in [t0,F('.043')]:
 x=t+F('.000161')
 d0=r0*(1-q-2*x)-10*C*x
 h=(u/F('.4')+F('3.35')*q+C*(1-d0))/(F('.963')-2*C)
 d=d0-2*h
 G=lambda j:d-(F('8.16')+F(4,j-1))*x-2*j*h
 H=1/(F(3,256)/G(16)+sum((F(1,(j-1)**2)-F(1,j*j))/G(j) for j in range(2,17)))
 print('piece windows',float(t),*map(float,[d0,d,h,G(2),G(16),H]))
 values=['.72858','.55149','.71949'] if t==t0 else ['.26399','.06035','.26012']
 assert all(z>F(z0) for z,z0 in zip((G(2),G(16),H),values))
 assert min(G(j) for j in range(2,17))>0 and H>F('.718')-16*(t-t0)
assert a-q/t0>L0+4*b*F('1e-8') and F('.718')/(4*t0)>b
print('passed')

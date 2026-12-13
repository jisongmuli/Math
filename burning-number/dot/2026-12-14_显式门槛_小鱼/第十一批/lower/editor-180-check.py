# Rational verification of editor-trunc.md. All inequalities exact.
from fractions import Fraction as F
def d(x):return F(str(x))
def ds(*xx):return tuple(map(d,xx))
def twig(k,xi,B,l0,t,K,w):
    k,xi,B,l0,t,K,w=ds(k,xi,B,l0,t,K,w)
    assert xi*(1-xi*k)>2+xi*k
    assert l0*(1-l0)>k*(2+l0*(1-l0))
    assert xi*k<1-l0 and (1+l0)/(1-l0)<K
    f=2+xi*xi*k/2
    G=lambda y:(xi*xi*k+(2+xi*k)*y)/(2-(xi+y)*k)
    b0=G(2+f*t/(1-t));assert 3*t-2*b0*k>2 and b0*k<t 
    b=b0
    for it in range(3): b=G(2+f*b*k/(1-b*k))
    assert b<B
    W=(1+f*k/2)/(1-(1-t+B*k)/2)
    assert 2-(xi+2)*k-f*k/(1-B*k)-W>w
    assert f*k/w<l0
    J=K*(2+B+f*B*k/(1-B*k))/(2-(xi+B)*k)
    print('twig: cap, b0, b, W, J coefficient',*(float(v) for v in (k,b0,b,W,J)))
    return J

# Final sharpening after editor-trunc, 0 < epsilon <= 0.000180, k >= 1e8.
e=d('.00018'); k=10**8; E=e+F(1,k); j=d(11.9)*E; R=1-e;u=d(2.001)
K,C0,omega0,wcut,lcut,Hlim,lam,ellb=ds(1.0095,11.6,.00209,.5023,1.0048,24.0,3.15,.9834)
twig(.00209,2.02,2.04,.0047,.9,1.0095,.92)
assert C0*E<omega0
ltop=2-Hlim*E
assert 1+2*j/(2-lcut)<2*wcut
assert (lcut*R**2-1)*(2-lcut)>2*j
assert (ltop*R**2-1)*Hlim>2*d(11.9)
z=2/lam;s=1-lam*e;P=2+z
h1,h0,B0,r=ds(8.66,3,4.5672,.01016)
for a,tau,c,T in [ds(.365,.62,1.14,.964),ds(.339,.66,1.016,s)]:
 ma=1+j/(1-a); mb=ma/R**2
 assert a<=(1-tau)*T and T-a>F(1,2)
 assert tau*(c-c*c/4)>F(1,2)
 assert tau/2+tau**2/(2*(1+tau))>tau-tau**2/2
 assert 2-tau-tau*(2-tau)**2/4>1 and tau*(2-tau)<c
 C=(1+c)*mb
 val=wcut*(T-C)+a*(C*R**2-wcut)
 if T!=s:
  g=2*ma-2*(mb-a)*(j/(1-T)+1)/(1+T-2*a)
  assert val>0 and C*R**2>wcut and g>d(.909)
  assert h1>max(3/R**2,(2+c)*mb*F(5,2)/g)
  assert h0>max(2*ma/R**2,(ma+2*a*(ma*(2+c)-g))/g)
  print("first",*(float(v) for v in (val,g,F(5,2)*(2+c)*mb/g,(ma+2*a*(ma*(2+c)-g))/g)))
 else:
  assert val>omega0*wcut/R**2 and C*R**2>wcut
  assert 1+j/d(.75)<3*a and K*(2+3*lam)<C0
  B=F(5,2)*(2+c)*mb-3
  rmin=2-2*ma+(mb-s)*P/(s-a)
  W=ma+(2*a+2*lam*e)*(ma*c+(mb-s)*P/(s-a)+P)
  assert B<B0 and rmin<r and W<4
  print("second",*(float(v) for v in (val,B,rmin,W)))
 assert 1+2*j/a<3*a*R**2
b=B0+r*h1;den=2*R*s*ltop
for pos in (0,1):
 nl=Hlim-2*lam*pos
 nu0=d('.055')
 nu1=d('.0142') if pos else d('.0266')
 assert (nl*nl*e)/den<nu1 and (2*nl*Hlim*e+Hlim**2/k)/den<nu0
 h=h1*(u+nu1)
 assert h0+nu0*h1<h<d('17.75')
 assert 1-(2+h*(1+P/(s-a))+u)*E>ellb
 assert (u+nu1)*z<2
 fc=max(4+(r+z)*h0+(b+z*h1)*nu0,(1+z)*(2+z+3*nu0)/R**2)
 ff=(u+nu1)*b+pos*((u+nu1)*h1*z-2*b+u)**2/(8*h1*z)+lam/(2*R)
 fs=3*(u+nu1)/R**2+u+lam/R
 assert max(fc,ff,fs)<d('11.295')
 assert K*d('11.295')/ellb<C0
 print("end",pos,*(float(v) for v in (nu0,nu1,h,fc,ff,fs,K*d('11.295')/ellb)))
print('PASS')


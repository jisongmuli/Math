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

# Truncated sum estimate for editor-bridge180, 0 < epsilon <= 0.000180, k >= 1e8.
e=d('.00018'); k=10**8; E=e+F(1,k); j=d(11.9)*E; R=1-e;u=d(2.001)
K,C0,omega0,wcut,lcut,Hlim,lam,ellb=ds(1.012,12.8,.00231,.5023,1.0048,24.0,2.84,.982)
twig(.00231,2.03,2.05,.0053,.9,1.012,.92)
assert C0*E<omega0
ltop=2-Hlim*E
assert 1+2*j/(2-lcut)<2*wcut
assert (lcut*R**2-1)*(2-lcut)>2*j
assert (ltop*R**2-1)*Hlim>2*d(11.9)
z=2/lam;s=1-lam*e;P=2+z
h1,h0,B0,r=ds(8.66,3,4.573,.01042)
for a,tau,c,T in [ds(.365,.62,1.14,.964),ds(.3405,.659,1.018,s)]:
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
  assert 1+j/d(.75)<3*a and K*(2+3*lam)<d(10.8)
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
 nu1=d('.0154') if pos else d('.0266')
 assert (nl*nl*e)/den<nu1 and (2*nl*Hlim*e+Hlim**2/k)/den<nu0
 h=h1*(u+nu1)
 assert h0+nu0*h1<h<d('17.56')
 assert 1-(2+h*(1+P/(s-a))+u)*E>ellb
 assert (u+nu1)*z<2
 fc=max(4+(r+z)*h0+(b+z*h1)*nu0,(1+z)*(2+z+3*nu0)/R**2)
 ff=(u+nu1)*b+pos*((u+nu1)*h1*z-2*b+u)**2/(8*h1*z)+lam/(2*R)
 fs=3*(u+nu1)/R**2+u+lam/R
 assert max(fc,ff,fs)<d('11.35')
 assert K*d('11.35')/ellb<C0
 print("end",pos,*(float(v) for v in (nu0,nu1,h,fc,ff,fs,K*d('11.35')/ellb)))


Z,a0,theta,jlo,ll,omega=ds(.003731,.90349,.993,.5214,1.0053,11.6)
assert d(17.56)*E<d(.0032)
assert omega*E/Z<d(.56)
assert jlo*Z>d(10.8)*E
assert d(11.35)/ellb<omega
assert ll-1>2*C0*E
Cmax=omega*E/Z/d(.956)
xmin=2*jlo/ll-omega*E/Z
xmax=omega*E*ll/(2-ll)
low=d(.31)*(d(.986)*(a0-Cmax-d(.155))-xmax/d(.999819))
upper=(omega*E*ll/Z-(2-ll)*xmin)/2
assert xmin>d(.4776) and xmax<d(.0022) and upper<d(.044)<d(.049)<low
assert jlo*Z/(omega*E)>d(.93) and ll/2<d(.93)
assert jlo*Z/(omega*E)>ll/2
assert (2*jlo-C0*E*ll/Z)/(2-ll)>d(.34)
assert 1-C0*E>d(.997)
n1=(ellb*C0-d(11.35))/(C0-d(10.8))/ll
n2=(d(17.56)+u)*E/(d(.997)-d(.96))
assert n1>d(.606) and n2<d(.096) and (n1-n2)*R>d(.49)
assert (d(.96)-C0*E*ll/d(.997))*R>d(.95)
print("G1 and arms",*(float(v) for v in (xmin,xmax,upper,low,n1,n2)))
Rmin,d0,g0,eta=ds(.999819,.925,.35,.00356)
assert Rmin*d(.93)>d0
assert 2*a0*Z*d(.984)/(2*d0-1)<d(.008)
assert (Rmin-d0)*(2*d0-1)>theta*a0*Z and Rmin-2*a0*Z>theta
assert 2*d(.997)>1/Rmin+d(.984)
nex=3*Z/(d(.15)-eta)+F(1,k)
ngrid=2*d(.0032)/g0+F(1,k)
assert nex<d(.077) and ngrid<d(.019)
assert ll+g0+d(.20)<2*d0
assert (d(.49)-nex-ngrid)*d(.34)>d(.13)
assert 1-(1-a0)/3>d(.9678)
from math import factorial
assert sum(d(.83)**t/factorial(t) for t in range(10))*d(.43651)>1
r=d(.3722)/d(.43651);assert r>d(.846)
assert a0-d(.83)*d(.0322)-r*d(.34)>d(.586)
assert theta*d(.586)>d(.58)>d(.56)
print("charge",*(float(v) for v in (nex,ngrid,(d(.49)-nex-ngrid)*d(.34))))
print('PASS')


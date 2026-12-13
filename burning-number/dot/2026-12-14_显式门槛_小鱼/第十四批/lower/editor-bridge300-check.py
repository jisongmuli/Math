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
e=E=d('.00030001'); k=10**8; R=1-e; u=d(2.001); Z=d(.003999)
Ji,K,C0,omega0,lcut,Hlim,lam,ellb,h0,a1,T1,nuzero,nuplus,HH=ds(12.5,1.037,25,.00751,1.00855,25.5,3.1,.97,3.2,.365,.964,.0495,.0285,18.8)
assert 1/(k*e)<1/d(30000)
assert HH*e<d(.0057)
assert lam*e/Z<d(.8499)
assert K*(2+lam)*e<d(.493)*Z
assert d(.018)>2*C0*e and 1/(1-C0*e)<d(1.008)
assert Ji*e<d(.0038) and 2*Ji<=C0
twig(.00751,2.05,2.11,.018,.90,1.037,.88)
for light,wcut,h1,B0,r,a2,tt,cc in [ds(0,.5039,9.16,4.624,.018,.34465,.6545,1.03),ds(1,.50001,9.11,4.54,.0062,.33865,.661,1.014)]:
 j=Ji*E
 assert C0*E<omega0
 ltop=2-Hlim*E
 if light:assert lcut/2<d(.509) and 1<2*wcut
 else:assert 1+2*j/(2-lcut)<2*wcut
 assert (lcut*R**2-1)*(2-lcut)>2*j
 assert (ltop*R**2-1)*Hlim>2*Ji
 z=2/lam;s=1-lam*e;P=2+z
 
 for a,tau,c,T in [ds(a1,.62,1.14,T1),ds(a2,tt,cc,s)]:
  ma=d(1) if light else 1+j/(1-a); mb=ma/R**2
  assert a<=(1-tau)*T and T-a>F(1,2)
  assert tau*(c-c*c/4)>F(1,2)
  assert tau/2+tau**2/(2*(1+tau))>tau-tau**2/2
  assert 2-tau-tau*(2-tau)**2/4>1 and tau*(2-tau)<c
  C=(1+c)*mb
  val=wcut*(T-C)+a*(C*R**2-wcut)
  if T!=s:
   g=2*ma-2*(mb-a)*(j/(1-T)+1)/(1+T-2*a)
   assert val>0 and C*R**2>wcut and g>0
   assert h1>max(3/R**2,(2+c)*mb*F(5,2)/g)
   assert h0>max(2*ma/R**2,(ma+2*a*(ma*(2+c)-g))/g)
   print("first",*(float(v) for v in (val,g,F(5,2)*(2+c)*mb/g,(ma+2*a*(ma*(2+c)-g))/g)))
  else:
   assert val>omega0*wcut/R**2 and C*R**2>wcut
   assert 1+j/d(.75)<3*a and K*(2+lam)*e<d(.493)*Z
   B=F(5,2)*(2+c)*mb-3
   rmin=2-2*ma+(mb-s)*P/(s-a)
   W=ma+(2*a+2*lam*e)*(ma*c+(mb-s)*P/(s-a)+P)
   assert B<B0 and rmin<r and W<4
   print("second",*(float(v) for v in (val,B,rmin,W)))
  assert (3*a*R**2-1)*(1-a)>j and (2*R**2-1)*a/2>j
 den=2*R*s*ltop
 assert Hlim**2*e/den<nuzero and (Hlim-2*lam)**2*e/den<nuplus
 h=h1*(u+nuzero)+h0/d(30000)
 assert h<HH and 1-(2+HH*(1+P/(s-a))+u)*E>ellb
 cc=d(1.571)
 assert 4/d(30000)+lam*(HH+u)*e+lam/(2*R)<cc
 assert (z+r)*h0/30000<d(.0002)
 cap=d(6.16)
 assert (P/30000+3*(u+nuzero))/R**2<cap
 assert ((1+z)*P/30000+3*(u+nuzero))/R**2<cap
 assert u+nuzero<lam
 assert u+cap<B0*(u+nuplus)
 assert (B0*(u+nuzero)-u)/(1-r)>cap
 print("H,L",float(h),float(1-(2+h*(1+P/(s-a))+u)*E))
 cmax=d(1.5712)
 assert cc+d(.0002)<=cmax and (r+z)*h0/30000<d(.0002)
 # A/(e k'): linear pieces and the high quadratic, all active intervals closed outward.
 tw=lam*e/Z
 ops=[(0,1-r,cmax+u,(B0*(u+nuzero)-u)/(1-r),0),
      (1-r,1,cmax+(B0+(r-1)*h1)*(u+nuzero),h1*(u+nuzero),0)]
 v=B0+(r-1)*h1
 ops.append((d(1),1+z,cmax+v*(u+nuplus+lam)-u*lam/2,h1*(u+nuplus+lam)-v*lam+u*lam/2,-h1*lam))
 ops.append((d(1),1+z,cmax+u+cap,0,0))
 # Bound A*e/wZ-cp*lam*e/Z*(y-t)_+ where w<=1.
 def goal(w,t,cp=1):
  w,t,cp=ds(w,t,cp)
  best=0;arg=0
  for lo,hi,a,b,c in ops:
   for l,h,flag in [(lo,min(t,hi),0),(max(lo,t),hi,1)]:
    if l>h:continue
    A=a*e/(w*Z)+flag*cp*tw*t
    B=b*e/(w*Z)-flag*cp*tw
    C=c*e/(w*Z)
    for y in ((l,h) if not C else (l,h,max(l,min(h,-B/(2*C))))):
     val=A+B*y+C*y*y
     if val>best:best=val;arg=y
  print('bound',float(w),float(t),float(cp),float(best),float(arg))
  return best
 if not light:
  assert goal(2*ellb/d(1.018),.49)<d(.330)
 else:
  assert goal(1,0,0)<d(.854)
  assert goal(ellb,0,0)<d(.880)
  assert goal(ellb,.983)<d(.852)
  assert goal(ellb/d(.61),.88)<d(.491)
print("PASS e=.000300 bridge")


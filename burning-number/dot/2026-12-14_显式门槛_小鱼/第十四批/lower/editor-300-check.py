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
def passrow(j,p,a,T,lam,gg,h1,h0,tau,c,B0,r,FC,Lc,nu=0,K=1,C0=0,res=0,w0=0,wm=3,lcut=1.006,Jmul=0):
    j,a,T,lam,gg,h1,h0,tau,c,B0,r,FC,Lc,nu,K,C0,res,w0,wm,lcut,Jmul=ds(j,a,T,lam,gg,h1,h0,tau,c,B0,r,FC,Lc,nu,K,C0,res,w0,wm,lcut,Jmul)
    if Jmul:
        assert Jmul*E<=j
    phi=F(5,2) if w0 else p
    al=bool(nu)
    z=2/lam; s=1-lam*e; P=2+z
    ma=1 if j==d(.19) else 1+j/(1-a); mb=ma/R**2
    if p>=7:
        assert (p-1)*a>=d(1.002) and 1-(p-2)*a/2<d(.60)
        assert (1-R**2)*(2+d(.6)**2/d(.4))<d(.002)
    else:
        assert (p*a*R**2-1)*(1-a)>j and (2*R**2-1)*(p-2)*a/2>j and p*a<2
    assert T-a>=F(1,2) and a<=(d(.38) if al else d(.36))*T
    C1=d(3.14) if al else d(3.065)
    assert a<=(1-tau)*s and s-a>F(1,2)
    g=2*ma-2*(mb-a)*(j/(1-T)+1)/(1+T-2*a)
    assert g>gg>0
    assert max(p/R**2,C1*mb*p/gg)<h1 and max(2*mb,(ma+2*a*(ma*C1-gg))/gg)<h0
    u1=u+nu
    h=h1*u1
    assert h0+nu*h1<h
    B=(2+c)*phi*mb-2*(phi-1)*al
    rmin=2-2*ma+(mb-s)*P/(s-a)
    W=ma+(2*a+2*lam*e*al)*(ma*c+(mb-s)*P/(s-a)+P)
    assert W<4 and B<B0 and rmin<r
    b=B0+h1*r
    if al:
        assert tau*(c-c*c/4)>F(1,2)
        assert tau/2+tau**2/(2*(1+tau))>tau-tau**2/2
        assert 2-tau-tau*(2-tau)**2/4>1
        assert 1+j/d(.75)<wm*a and wm>=3
        assert K*(2+wm*lam)<C0 and u1*z<2
        nmin=res**2*C0**2*E/(2*R*s*(2-res*C0*E))
        assert nmin<nu
        if w0:
            assert Jmul
            assert 1+2*j/(2-lcut)<2*w0
            assert (lcut*R**2-1)*(2-lcut)>2*j
            assert ((2-res*C0*E)*R**2-1)*res*C0>2*Jmul
            C=(1+c)*mb
            val=w0*(s-C)+a*(C*R**2-w0)
            assert val>C0*E*w0/R**2
            print('low mass, threshold',float(val),float(C0*E*w0/R**2))
        fc=max(4+(r+z)*h0+(b+z*h1)*nu,(1+z)*(2+z+p*nu)/R**2)
        f1=u1*b+(u1*h1*z-2*b+u)**2/(8*h1*z)+lam/(2*R)
        f2=p*u1/R**2+u+lam/R
    else:
        fc=max(4+(r+z)*h0,P**2/R**2)
        f1=u*b+max(0,u*h1*z-2*b)**2/(8*h1*z)+lam/R
        f2=P*p*u/R**2+lam/R
    L=1-(2+h*(1+P/(s-a))+u)*E
    if not al:
        cap=P/(R**2*(s-a))
        assert cap>2 and P<B0*u
        L=max(L,1-((cap-1)*h+B0*u+3+u+2*a*(cap+c))*E)
    print('j,g,B,r,W,fc,f1,f2,L,h,C',*(float(v) for v in (j,g,B,rmin,W,fc,f1,f2,L,h,(FC*K+(0 if al else u))/Lc)))
    assert max(fc,f1,f2)<FC and L>Lc
    if al:assert FC*K/Lc<C0
    else:assert (FC+u)/Lc<C0
    return h
e=d(.0003);E=e+F(1,10**8);R=1-e;u=d(2.001)
assert 2/R<u
passrow(.19,10,.112,.612,13.6,.09259,332,18,.64,1.065,30.67,.0114,85,.694,C0=126)
passrow(.10,6,.214,.714,7,.336,62,9.2,.64,1.065,20.75,.125,64.3,.914,C0=73)
passrow(.05,4,.293,.814,5,.532,25,6.6,.64,1.065,13.14,.107,37,.942,C0=42)
passrow(.027,4,.275,.85,4,.68,19,3.6,.64,1.065,12.74,.063,32.1,.960,C0=36)
def pair(o,b,cap):
 o,b,cap=ds(o,b,cap)
 assert b*(1-b)>o*(2+b*(1-b)) and (1+b)/(1-b)*o<cap
 G=lambda t:(b*b+(2+b)*t)/(2-b-t)
 B=G(8*o)
 assert B<d(.75)
 for _ in range(5):B=G(2*o/(1-B))
 T=2*o/(1-B)
 W=(1+o)/(1-(d(.25)+B)/2); w=2-b-T-W
 A=(2+b)/(2-b-T);D=b*b/(2-b-T)
 val=(1-W/2)*b+W*D/2+2*o*max((1+W*A/2)/(1-B),W/(2*w))
 assert 0<w<W<2 and val<2*cap
 print('pair',*(float(z) for z in (B,T,W,w,A,D,val/2)))
assert d(.112)-R**2*d(.112)**2<d(.10)
assert 126*E<d(.03781) and 73*E<d(.02191) and 42*E<d(.01261) and 36*E<d(.01081)
pair(.03781,.0865,.10)
pair(.02191,.0475,.05)
pair(.01261,.0263,.027)
pair(.01081,.02245,.0225)

for tau,c in [ds(.62,1.14),ds(.64,1.065)]:
    assert tau*(c-c*c/4)>F(1,2)
    assert tau/2+tau**2/(2*(1+tau))>tau-tau**2/2
    assert 2-tau-tau*(2-tau)**2/4>1 and tau*(2-tau)<c
twig(.00691,2.05,2.09,.017,.90,1.04,.88)
assert 23*E<d(.00691)
passrow(.0225,3,.3455,.910,5.5,.65,15.1,4.6,.653,1.033,5.43,.066,20.45,.942,.692,1.04,23,4.14,wm=3)
e=d('.0003'); k=10**8; E=e+F(1,k); R=1-e; u=d(2.001)
def late(Ji,K,C0,omega0,wcut,lcut,Hlim,lam,ellb,h1,h0,B0,r,a1,T1,a2,tt,cc,nu0,nuzero,nuplus,HH,FF):
 Ji,K,C0,omega0,wcut,lcut,Hlim,lam,ellb,h1,h0,B0,r,a1,T1,a2,tt,cc,nu0,nuzero,nuplus,HH,FF=ds(Ji,K,C0,omega0,wcut,lcut,Hlim,lam,ellb,h1,h0,B0,r,a1,T1,a2,tt,cc,nu0,nuzero,nuplus,HH,FF)
 j=Ji*E
 assert C0*E<omega0
 ltop=2-Hlim*E
 assert 1+2*j/(2-lcut)<2*wcut
 assert (lcut*R**2-1)*(2-lcut)>2*j
 assert (ltop*R**2-1)*Hlim>2*Ji
 z=2/lam;s=1-lam*e;P=2+z
 
 for a,tau,c,T in [ds(a1,.62,1.14,T1),ds(a2,tt,cc,s)]:
  ma=1+j/(1-a); mb=ma/R**2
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
 
  nu1=nuplus if pos else nuzero
  assert (nl*nl*e)/den<nu1 and (2*nl*Hlim*e+Hlim**2/k)/den<nu0
  h=h1*(u+nu1)
  assert h0+nu0*h1<h<HH
  assert 1-(2+h*(1+P/(s-a))+u)*E>ellb
  assert (u+nu1)*z<2
  fc=max(4+(r+z)*h0+(b+z*h1)*nu0,(1+z)*(2+z+3*nu0)/R**2)
  ff=(u+nu1)*b+pos*((u+nu1)*h1*z-2*b+u)**2/(8*h1*z)+lam/(2*R)
  fs=3*(u+nu1)/R**2+u+lam/R
  assert max(fc,ff,fs)<FF
  assert K*FF/ellb<C0
  print("end",pos,*(float(v) for v in (nu0,nu1,h,fc,ff,fs,K*FF/ellb)))

twig(.00421,2.04,2.07,.010,.90,1.021,.89)
late(23,1.021,14,.00421,.5071,1.0148,47.3,3.68,.964,10.6,4,4.70,.03,.367,.967,.349,.65,1.04,.344,.17,.122,24,13.05)

twig(.00376,2.04,2.07,.0085,.90,1.018,.90)
late(14,1.018,12.5,.00376,.5044,1.0093,28.55,3.3,.97,9.3,3.4,4.618,.019,.365,.964,.3435,.656,1.026,.125,.063,.037,19.2,11.87)

assert d(19.2)*E<d(.0058) and d(12.5)*E<d(.0038)
print("PASS e=.000300")

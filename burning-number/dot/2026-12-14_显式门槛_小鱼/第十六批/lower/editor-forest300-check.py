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

e=d(.00030001);R=1-e;u=d(2.001);uQ=d(2.027);Z=d(.00416);eta=d(.0000801);w=eta/e
assert 2/R<u and u*F(323,319)<uQ
def peak(A,B,C,lo=0,hi=1):
 assert C<=0
 return max(A+B*x+C*x*x for x in [lo,hi]+([max(lo,min(hi,-B/(2*C)))] if C else []))
def row(j,p,a,T,lam,gg,h1,h0,tau,c,B0,r,C0,Lc,K=1,Hlim=0,wcut=0,lcut=0,a1=0):
 j,a,T,lam,gg,h1,h0,tau,c,B0,r,C0,Lc,K,Hlim,wcut,lcut,a1=ds(j,a,T,lam,gg,h1,h0,tau,c,B0,r,C0,Lc,K,Hlim,wcut,lcut,a1)
 signed=K>1
 phi=F(5,2) if wcut else p
 a1=a1 or a
 R2=R**2;z=2/lam;s=1-lam*e;P=2+z
 ma1=(1 if j==d(.19) else 1+j/(1-a1));mb1=ma1/R2
 ma=(1 if j==d(.19) else 1+j/(1-a));mb=ma/R2
 if p>=7:
  assert (p-1)*a>=d(1.002) and 1-(p-2)*a/2<d(.60)
  assert (1-R2)*(2+d(.6)**2/d(.4))<d(.002)
 else:
  for x in [a1,a]:
   assert (p*x*R2-1)*(1-x)>j and (2*R2-1)*(p-2)*x/2>j and p*x<2
 assert T-a1>=F(1,2) and a1<=(d(.38) if signed else d(.36))*T
 C1=d(3.14) if signed else d(3.065)
 assert a<=(1-tau)*s and s-a>F(1,2)
 g=2*ma1-2*(mb1-a1)*(j/(1-T)+1)/(1+T-2*a1)
 assert g>gg>0
 h1need=C1*mb1*phi/gg; h0need=F(3,2)*ma1/gg
 assert h1need<h1 and h0need<h0 and h0>=1 and F(3,2)*mb<P and P/(R2*(s-a))>2
 if C0==d(12.65):assert (h1*(u+Hlim**2*e/(2*R*s*(2-Hlim*e)))+h0*w)*e<d(.006)
 B=(2+c)*phi*mb-2*(phi-1)*signed
 rmin=2-2*ma+(mb-s)*P/(s-a)
 assert B<B0 and rmin<r
 b=B0+h1*r
 if signed:
  assert 1+j/d(.75)<3*a and K*(2+3*lam)<C0
  assert tau*(c-c*c/4)>F(1,2) and tau/2+tau**2/(2*(1+tau))>tau-tau**2/2 and 2-tau-tau*(2-tau)**2/4>1
  if wcut:
   assert 1+2*j/(2-lcut)<2*wcut
   assert (lcut*R2-1)*(2-lcut)>2*j
   assert ((2-Hlim*e)*R2-1)*Hlim*e>2*j
   for A,cc,mm,Y in [(a1,C1-2,mb1,T),(a,c,mb,s)]:
    C=(1+cc)*mm
    val=wcut*(Y-C)+A*(C*R2-wcut)
    assert 1+2*j/A<3*A*R2 and C*R2>wcut
    assert val>(C0*e*wcut/R2 if A==a else 0)
    print("low: ",float(val),float(C0*e*wcut/R2))
 W=max(F(3,2)*ma,2-1/P) if signed else max(P,F(3,2)*ma)
 U=Hlim**2*e/(2*R*s*(2-Hlim*e)) if signed else 0
 V=(Hlim-2*lam)**2*e/(2*R*s*(2-Hlim*e)) if signed else 0
 h=h1*(u+U)+w*h0
 F0=b*(u+U)+w*(r*h0+W)
 F1=peak(b*(u+V)+w*(r*h0+W),(u+V)*h1*z-2*b+w*z*h0+u*signed,-2*h1*z)
 Fmax=max(F0,F1)+lam/(2*R if signed else R)
 L=1-(d(.000067)+h*(1+P/(s-a))+uQ)*e
 if not signed:
  cap=P/(R2*(s-a))
  assert cap>2
  L=max(L,1-((cap-1)*h+B0*u+d(.000067)+uQ+max(P,F(3,2))*w)*e)
 if signed:
  cap=P/(R2*(s-a))
  L=max(L,1-(h*(1+mb*(cap-2))+w*P+B0*(u+U)/R2+uQ+d(.000067))*e)
 Creq=(Fmax*K+(0 if signed else uQ))/L
 print("row j,g,B,r,h1need,h0need,U,V,F0,F1,F,h,L,Creq,cap",*(round(float(x),9) for x in [j,g,B,rmin,h1need,h0need,U,V,F0,F1,Fmax,h,L,Creq,Creq*e]))
 assert L>Lc and (Fmax*K+(0 if signed else uQ))/Lc<C0
 return Creq*e
row(.19,10,.112,.612,13.6,.09259,332,16.3,.64,1.065,30.67,.0114,126.1,.6937)
row(.10,6,.214,.714,7,.336,62,5.2,.64,1.065,20.75,.125,73.2,.914)
row(.05,4,.293,.814,5,.532,25,3.1,.64,1.065,13.14,.107,42,.942)
row(.027,4,.275,.85,4,.68,19,2.4,.64,1.065,12.74,.063,36,.9628)
row(.0225,3,.3455,.910,5.5,.65,15.1,2.4,.653,1.033,5.43,.066,23,.96,1.04,95.22)
row(23*e,3,.349,.967,3.68,.757,10.6,2.01,.65,1.04,4.70,.03,14,.9753,1.021,47.3,.5071,1.0148,.367)
row(14*e,3,.3435,.964,3.3,.850,9.31,1.8,.656,1.026,4.618,.019,12.9,.978,1.018,28.55,.5043,1.0093,.365)
row(12.9*e,3,.343,.964,3.22,.860,9.2,1.76,.6563,1.0257,4.614,.0182,12.65,.9785,1.0166,26.33,.50395,1.0086,.365)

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
assert d(126.1)*e<d(.03785) and d(73.2)*e<d(.02197) and 42*e<d(.01261) and 36*e<d(.01081)
pair(.03785,.0866,.10)
pair(.02197,.0477,.05)
pair(.01261,.0263,.027)
pair(.01081,.02245,.0225)

for tau,c in [ds(.62,1.14),ds(.64,1.065)]:
    assert tau*(c-c*c/4)>F(1,2)
    assert tau/2+tau**2/(2*(1+tau))>tau-tau**2/2
    assert 2-tau-tau*(2-tau)**2/4>1 and tau*(2-tau)<c

for c0,om,xi,B,l0,t,K,w0 in [ds(23,.00691,2.05,2.09,.017,.90,1.04,.88),ds(14,.00421,2.04,2.07,.010,.90,1.021,.89),ds(12.9,.00388,2.04,2.07,.0088,.90,1.018,.9),ds(12.65,.00380,2.04,2.07,.0082,.96,1.0166,.935)]:
 assert c0*e<om
 twig(om,xi,B,l0,t,K,w0)
assert d(12.65)*e<d(.003796)
# Conditional bridge, with identical normalizations.
e=E=d('.00030001'); k=10**8; R=1-e; u=d(2.001); Z=d(.00416)
Ji,K,C0,omega0,lcut,Hlim,lam,ellb,h0,a1,T1,nuzero,nuplus,HH=ds(12.65,1.037,25,.00751,1.00855,25.61,3.1,.969,1.8,.365,.964,.0497,.0286,19.6)
w=d('.0000801')/e
assert d(.885)*Z*2<C0*e and 1/(k*e)<1/d(30000)
assert HH*e<d(.006)
assert lam*e/Z<d(.8499)
assert K*(2+lam)*e<d(.50)*Z
assert d(.018)>2*C0*e and 1/(1-C0*e)<d(1.008)
assert Ji*e<d(.0038) and 2*Ji/d(1.018)<=C0
twig(.00751,2.05,2.11,.018,.90,1.037,.88)
for light,wcut,h1,B0,r,a2,tt,cc in [ds(0,.5039,9.18,4.625,.01825,.34465,.6545,1.03),ds(1,.50001,9.13,4.54,.0062,.33865,.661,1.014)]:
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
   assert h0>F(3,2)*ma/g
   print("first",*(float(v) for v in (val,g,F(5,2)*(2+c)*mb/g,F(3,2)*ma/g)))
  else:
   assert val>omega0*wcut/R**2 and C*R**2>wcut
   assert 1+j/d(.75)<3*a and K*(2+lam)*e<d(.50)*Z
   B=F(5,2)*(2+c)*mb-3
   rmin=2-2*ma+(mb-s)*P/(s-a)
   W=F(3,2)*ma
   assert B<B0 and rmin<r and W<4
   print("second",*(float(v) for v in (val,B,rmin,W)))
  assert (3*a*R**2-1)*(1-a)>j and (2*R**2-1)*a/2>j
 den=2*R*s*ltop
 assert Hlim**2*e/den<nuzero and (Hlim-2*lam)**2*e/den<nuplus
 h=h1*(u+nuzero)+h0*w
 assert h<HH and 1-(d(.000067)+HH*(1+P/(s-a))+d(2.027))*E>ellb
 W=d(1.63)
 assert max(2-1/P,F(3,2)*ma)<W
 up=d(2.027)
 cmax=lam*(HH+up)*e+lam/(2*R)+W*w
 c4=lam/(2*R)+P*w
 b0=u+nuzero
 hd=h0*w
 print("HH, L, cmax,c4",*(float(z) for z in (h,1-(d(.000067)+h*(1+P/(s-a))+d(2.027))*E,cmax,c4)))
 tw=lam*e/Z
 ops=[(0,1-r,c4+u,(cmax+B0*b0-u-c4)/(1-r),0),
      (1-r,1,cmax+(B0+(r-1)*h1)*b0+(r-1)*hd,h1*b0+hd,0)]
 v=B0+(r-1)*h1
 ops.append((d(1),1+z,cmax+v*(u+nuplus+lam)-u*lam/2+(r-1)*hd,h1*(u+nuplus+lam)-v*lam+u*lam/2+hd,-h1*lam))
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
  assert goal(2*ellb/d(1.018),.49)<d(.345)
 else:
  assert goal(1,0,0)<d(.858)
  assert goal(ellb,0,0)<d(.885)
  assert goal(ellb,.983)<d(.856)
  assert goal(ellb/d(.59),.88)<d(.50)
print("PASS forest e=.00030001 Z=.00416")


# Standalone rational arithmetic audit of redteam-29.md. No imports beyond stdlib.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(v) for v in args)
e=d('.000029')
k=20000000000
E=e+F(1,k)
R=1-e
u=d('2.001')
def sq(z): return F(isqrt(int(z*10**70))+1,10**35)
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-120)<u*e
for t,bound in [(.599,1.600),(.901,1.902),(.376,1.404),(.992,2),(.354,1.36)]:
    t=d(t)
    assert (1-t*t)/(R-t)<d(bound)
U=d('.012')
M=d('2.065')
assert 2*e/(R-d('.992'))<d('.0075')
for b,l,cap0,unit in [(17,.23,.011610,.026),(19,.256,.012961,.043),(23,.30,.015664,.058),(31,.36,.021077,.115),(46,.425,.031243,.083),(62,.48,.042114,.059),(79,.515,.053694,.133),(95,.54,.064622,.180),(105,.56,.071466,.029),(113,.57,.076949,.015),(117,.573,.079693,.051),(120,0,.081752,0)]:
    l,cap0,unit=ds(l,cap0,unit)
    p,r0,a,small=(40,d('.958'),d('.034'),d('1.526')) if b<=31 else (18,d('.914'),d('.078'),d('1.570'))
    assert 1+a+d('.0075')+1/M<small
    D=u*e*(2*b+F(1,4))
    assert 2*e+(d('5.804')+4*D)*D<cap0<U
    assert 2+p*D<5*r0-2
    r=1-sq(F(5))*l/2
    Z=lambda x,c:r*x+r*r*(b-x)/4-u*e*b-M*max(1,x)+c-32*e*b/R**2
    assert Z(0,0)>unit
    for h0,p0,c in [(small,p,0),(6-4*r0,2*p,M*r0-1)]:
        assert (r-r*r/4-M)*h0+c<0 and Z(h0+p0*u*e*b,c)>unit
    U=l*l/4
for h0,h1,p,c in [(2,d('1.57'),18,0),(d('2.344'),d('2.344'),36,M*d('.914')-1)]:
    h=h0/120+p*u*e
    f=(M*h1-c)/120+M*p*u*e+32*e/R**2
    a=(2*u*e*F(118,114)+f)/(1-h)
    assert a<d('.0392')
    print('terminal',float(h),float(f),float(a))
assert d('1.73')*d('.04')+d('3.11')*e<d('.07')
def branch(cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be):
    cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be=ds(cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be)
    assert 2*K+4*e<eta*(1-eta)
    assert d('2.25')/cq<=2 and cf>=1 and 2*K/cq<=Q
    C=(1+eta)/(1-eta-2*e)
    assert 1/(1-K)<of and C*(1+eta)<oq and (1+C)*(1+eta)/2<of and 1+C<oe
    G=lambda x:4*e+(eta**2+(2+eta)*x)/(2-eta-x)
    assert 2*G(Q)<z*z
    assert G(2*K/d('.3'))<d('.7')-z
    assert G(2*K/(1-z))<z1 and G(2*K/(1-z1))<z2
    T=2*K/(1-z2)
    assert (1+K)/(R-(d('.3')+z2)/2)<W1 and 2-eta-T-W1>w
    assert (1+K)/(R-(z2+2*K/w)/2)<W2<2*s and 2-eta-T-W2>ww
    A=eta/(2-eta-T)
    C0=(2+eta)/(2-eta-T)
    assert 4*e+eta**2/(2-eta-T)+2*K*max(C0/(1-z2),1/ww)<2*s-1-z2
    C1=C0/(1-A)
    assert 1+C1<Bq<oq
    assert max((C1+2*s-1)/(1-z2),s*(1+C1)/(1-z2),1/((1-A)*ww))<Bf<=of
    assert 2+4/(1-A)<Be<=2*oe
    print('double coefficients',*(float(x) for x in [1+C1,max((C1+2*s-1)/(1-z2),s*(1+C1)/(1-z2),1/((1-A)*ww)),2+4/(1-A)]))
branch(2,1,.04,.088,.04,.32,.50,.61,3.46,1.73,3.11,.145,.115,1.313,1.206,.63,2.205,1.723,6.204)
branch(2.01,1.015,.0012,.0026,.0012,.052,.81,.99,2.01,1.015,3.006,.0027,.00255,1.18,1.0041,.5026,2.006,1.013,6.006)
def dense(j,p,a,t,lam,h,F0,L0,C,cutcap,gcap,Jcap):
    j,a,t,lam,h,F0,L0,C,cutcap,gcap,Jcap=ds(j,a,t,lam,h,F0,L0,C,cutcap,gcap,Jcap)
    M=lambda t:1+j/(R-t)
    ma=M(a)
    cut=M(1-(p-2)*a/2)
    assert cut<cutcap<p*a and (p-2)*a<2
    s=1-lam*e
    P=2*lam/(lam-1)
    assert a<=d('.36')*min(t,s) and min(t,s)-a>F(1,2)
    B=d('3.065')*ma*p
    A=lambda r,m:2*ma-(ma-r)*m/(r-a)
    W=lambda r,m:ma+2*a*(ma*d('1.065')+(ma-r)*m/(r-a)+m)
    g=A(t,M(t))-M(t)
    assert g>gcap>0 and W(t,M(t))<4 and W(s,P)<4 and lam>4
    assert max(M(t),p*u,4/g,B*u/g)<h
    assert P>A(s,P)
    F1=(P-A(s,P))*h+B*u+lam+d('.001')
    assert lam/R**2<lam+d('.001') and max(F1,P*p*u+lam+d('.001'))<F0
    L1=1-(2+h+P*h/(s-a)+u)*E
    assert L1>L0
    if p==6:
        cost=(2*u+F0)/L0
        assert cost<C and C*E<d('.04')
        assert (d('1.73')*C+d('3.11'))*E<Jcap
    else:
        cost=(d('2.01')*u+d('1.015')*F0)/L0
        assert cost<C and C*E<d('.0012')
        assert C+d('3.006')<=Jcap
    print('cut,g,H,F,L,cost',*(float(i) for i in (cut,g,B*u/g,F1,L1,cost)))
dense(.07,6,.20,.824,17,215,97,.977,104,1.176,.1869,.0055)
dense(.0055,3,.345,.96,7.8,24,33.74,.9967,38.5,1.032,.7896,41.506)
dense(.00122,3,.336,.975,7.3,20.3,32.25,.9972,36.9,1.0073,.9107,39.906)
assert d('41.506')*E<d('.00122')
assert 400*(d('2.10')*d('39.906')+d('1.72'))*E<d('.993')
print('PASS')

# Standalone rational arithmetic audit of redteam-25.md. No imports beyond stdlib.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(v) for v in args)
e=d('.000025')
k=30000000000
E=e+F(1,k)
R=1-e
u=d('2.001')
def sq(z): return F(isqrt(int(z*10**70))+1,10**35)
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-150)<u*e
for t,bound in [(.599,1.600),(.901,1.902),(.376,1.404),(.992,2),(.778,1.779)]:
    t=d(t)
    assert (1-t*t)/(R-t)<d(bound)
U=d('.012')
M=d('2.065')
C=[(d('1.779'),18,0),(2,18,M*d('.7')-1),(d('2.344'),36,M*d('.914')-1)]
for b,l,cap0,unit in [(20,.235,.011753,.070),(23,.27,.013500,.103),(29,.33,.016997,.075),(43,.41,.025167,.137),(68,.49,.039796,.201),(98,.54,.057416,.346),(120,.575,.070384,.157),(137,.59,.080431,.195),(145,.598,.085166,.157),(150,0,.088129,0)]:
    l,cap0,unit=ds(l,cap0,unit)
    D=u*e*(2*b+F(1,4))
    assert 2*e+(d('5.804')+4*D)*D<cap0<U
    assert 2+18*D<5*d('.914')-2
    r=1-sq(F(5))*l/2
    Z=lambda x,c:r*x+r*r*(b-x)/4-u*e*b-M*max(1,x)+c-32*e*b/R**2
    assert Z(0,0)>unit
    for h0,p,c in C:
        assert (r-r*r/4-M)*h0+c<0 and Z(h0+p*u*e*b,c)>unit
    U=l*l/4
for h0,p,c in C:
    h=h0/150+p*u*e
    f=(M*h0-c)/150+M*p*u*e+32*e/R**2
    a=(d('1.47')*u*e*F(148,144)+f)/(1-h)
    assert a<d('.03153')
    print('terminal',float(h),float(f),float(a))
assert d('1.49')*d('.032')+d('3.08')*e<d('.048')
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
branch(1.47,1,.032,.069,.04355,.33,.57,.71,2.1903,1.49,3.08,.115,.085,1.279,1.146,.60,2.155,1.481,6.155)
branch(2.01,1.012,.00095,.00205,.00095,.047,.81,.992,2.01,1.012,3.005,.00211,.00202,1.180,1.0032,.5021,2.005,1.011,6.005)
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
    if p==4:
        cost=(d('1.47')*u+F0)/L0
        assert cost<C and C*E<d('.032')
        assert (d('1.49')*C+d('3.08'))*E<Jcap
    else:
        cost=(d('2.01')*u+d('1.012')*F0)/L0
        assert cost<C and C*E<d('.00095')
        assert C+d('3.005')<=Jcap
    print('cut,g,H,F,L,cost',*(float(i) for i in (cut,g,B*u/g,F1,L1,cost)))
dense(.048,4,.292,.855,14.2,87,59.82,.9911,64,1.165,.3013,.0025)
dense(.0025,3,.339,.965,7.5,21.5,32.73,.9974,37.3,1.0148,.8697,40.305)
dense(.00101,3,.336,.975,7.3,20.1,32.17,.9976,36.7,1.0061,.9194,39.705)
assert d('40.305')*E<d('.00101')
assert 470*(d('2.05')*d('40.305')+d('1.77'))*E<d('.993')
print('PASS')

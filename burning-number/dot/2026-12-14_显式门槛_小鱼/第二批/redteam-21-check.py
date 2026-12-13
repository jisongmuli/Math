# Standalone rational arithmetic audit of redteam-21.md. No imports beyond stdlib.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(v) for v in args)
e=d('.000021')
k=50000000000
E=e+F(1,k)
R=1-e
u=d('2.001')
def sq(z): return F(isqrt(int(z*10**70))+1,10**35)
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-178)<u*e
for t,bound in [(.599,1.600),(.901,1.9015),(.397,1.407),(.9935,2),(.3525,1.369)]:
    t=d(t)
    assert (1-t*t)/(R-t)<d(bound)
U=d('.012')
for b,l,cap0,z0,zH in [(24,.228,.011825,1.248,.033),(26,.25,.012803,1.29,.031),(31,.29,.015249,1.452,.103),(42,.36,.020637,1.653,.13),(62,.42,.030450,2.251,.302),(84,.48,.041270,2.383,.265),(108,.52,.053105,2.589,.335),(132,.55,.064972,2.734,.363),(150,.575,.073895,2.61,.144),(165,.59,.081344,2.595,.062),(175,.597,.086317,2.647,.076),(178,0,.087810,0,0)]:
    l,cap0,z0,zH=ds(l,cap0,z0,zH)
    p,r0=(37,d('.9565')) if b<=42 else (14,d('.893'))
    D=u*e*(2*b+F(1,4))
    assert 2*e+(d('5.803')+4*D)*D<cap0<U
    assert 2+p*D<5*r0-2
    H=6-4*r0+2*p*u*e*b
    r=1-sq(F(5))*l/2
    Z=lambda x:r*x+r*r*(b-x)/4-u*e*b-d('2.065')*max(1,x)-32*e*b/R**2
    assert Z(0)>z0 and Z(H)>zH
    U=l*l/4
h=d('2.428')/178+28*u*e
assert (d('1.47')*u*e+d('2.065')*h+32*e/R**2)/(1-h)<d('.03181')
assert d('2.94')/R**2+d('2.065')<d('2.065')*d('2.428')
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
branch(2.01,1.01,.0008,.0017,.0008,.043,.81,.993,2.01,1.01,3.005,.0018,.0017,1.179,1.0027,.50175,2.004,1.009,6.004)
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
        cost=(d('2.01')*u+d('1.01')*F0)/L0
        assert cost<C and C*E<d('.0008')
        assert C+d('3.005')<=Jcap
    print('cut,g,H,F,L,cost',*(float(i) for i in (cut,g,B*u/g,F1,L1,cost)))
dense(.048,4,.292,.855,14.2,87,59.80,.9925,64,1.165,.3014,.0021)
dense(.0021,3,.338,.965,7.5,21,32.54,.9979,36.99,1.0125,.8817,39.995)
dense(.00085,3,.336,.975,7.3,20,32.13,.9980,36.58,1.0051,.926,39.585)
assert d('39.995')*E<d('.00085')
assert 530*(d('2.05')*40+d('1.77'))*E<d('.933')
print('PASS')

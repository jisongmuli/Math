# Rational check for redteam-50.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('.000050')
k=10**9
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('.0101')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-80)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('.012')
for b,p,a,l,pc,alpha,lim,z0 in [
    (14,26,0.01,0.23,3,0.231,0.011901,0.027),
    (15,26,0.011,0.246,3,0.247,0.012996,0.04),
    (17,26,0.012,0.275,3,0.276,0.014943,0.057),
    (20,26,0.014,0.313,3,0.314,0.017713,0.062),
    (26.6,26,0.016,0.378,3,0.379,0.023853,0.034),
    (38,26,0.019,0.442,3,0.443,0.034218,0.087),
    (49.5,16,0.036,0.493,4,0.247,0.048761,0.051),
    (62,16,0.038,0.528,4,0.265,0.060028,0.047),
    (71,16,0.04,0.547,4,0.274,0.067978,0.05),
    (77,16,0.04,0.557,4,0.279,0.073144,0.032),
    (80,16,0.041,0.562,4,0.282,0.075823,0.008),
    (77.5,26,0.0528,0,4,0.401,0.078583,0),
]:
    b,a,l,alpha,lim,z0=ds(b,a,l,alpha,lim,z0)
    v=1-c-a
    Lm=2*b+d('.02')
    D=u*Lm
    y=v/2+alpha
    assert y<R
    rho=slow(U-2*e)
    mid=m(y)
    if l and y<=R-l/2: mid=min(mid,2*y+l)
    bound=2*e+(1-v)**2+(pc*(1-rho)+2*mid-2*v+pc*D)*D
    assert bound<lim<U
    print('window',float(b),float(bound))
    if not l:
        assert m(1-(p-2)*a/2)<p*a and m(1-(pc-2)*alpha/2)<pc*alpha
        break
    assert (pc-2)*alpha>l+2*e and (p-2)*a>l+2*e
    r=1-sup(F(5))*l/2
    h=1-32*e-a
    d0=1+c-l-a
    assert r>0 and 0<d0<v and d0+a<R-l/2
    assert F(3,4)-M+h<0
    lo=100
    for L in (b,Lm):
        for t in (0,d0,v):
            H=min(1+t+a+c,2*t+2*a+l)+p*u*L
            z=H-2*t
            assert z>=0 and L>H
            V=r*H+r*r*(L-H)/4-u*L-1-M*(H-t)+z*(min(2*t,h)-p*D)-max(0,z-h/2)**2-32*e*L/R**2
            lo=min(lo,V)
    assert lo>z0
    print('Z',float(lo))
    U=l*l/4
f=(M*(1+a+c)+1)/b+M*p*u+32*e/R**2
qf=(2*u*(b-2)/(b-6)+f)/(1-2/b-p*u)
assert qf<d('.04983')
print('qf',float(qf))
assert d('1.98')*d('.05')+d('3.14')*e<d('.10')
def branch(cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be):
    cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be=ds(cq,cf,K,eta,Q,z,w,ww,oq,of,oe,z1,z2,W1,W2,s,Bq,Bf,Be)
    assert 2*K+4*e<eta*(1-eta)
    assert d('2.25')/cq<=2 and cf>=1 and 2*K/cq<=Q
    C=(1+eta)/(1-eta-2*e)
    assert 1/(1-K)<of and C*(1+eta)<oq and (1+C)*(1+eta)/2<of and 1+C<oe
    G=lambda x:4*e+(eta**2+(2+eta)*x)/(2-eta-x)
    assert 2*G(Q)<z*z
    for lo,hi in [(0,d('.01')),(d('.01'),d('.02')),(d('.02'),K)]:
        assert G(lo+(2*K-2*lo)/d('.3'))+sup(2*G(hi))<d('.655')
    assert G(2*K/(1-z))<z1 and G(2*K/(1-z1))<z2
    T=2*K/(1-z2)
    assert (1+K)/(R-(d('.3')+z2)/2)<W1 and 2-eta-T-W1>w
    Y=lambda u:4*e+eta**2/(2-eta-T)+2*K*max(1/u,(2+eta)/(2-eta-T)/(1-z2))
    assert Y(w)<d('.264')
    assert (1+K)/(R-Y(w)/2)<W2<2*s and 2-eta-T-W2>ww
    assert Y(ww)<d('.190')
    A=eta/(2-eta-T)
    C0=(2+eta)/(2-eta-T)
    assert 4*e+eta**2/(2-eta-T)+2*K*max(C0/(1-z2),1/ww)<2*s-1-z2
    C1=C0/(1-A)
    assert 1+C1<Bq<oq
    assert max((C1+2*s-1)/(1-z2),s*(1+C1)/(1-z2),1/((1-A)*ww))<Bf<=of
    assert 2+4/(1-A)<Be<=2*oe
    print('double coefficients',*(float(x) for x in [1+C1,max((C1+2*s-1)/(1-z2),s*(1+C1)/(1-z2),1/((1-A)*ww)),2+4/(1-A)]))

branch(2,1,.05,.114,.05,.365,.39,.55,3.96,1.98,3.14,.21,.165,1.369,1.210,.68,2.280,1.964,6.277)
print('PASS')

# Rational check for redteam-40.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('.000040')
k=10**10
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-98)<u
assert m(d('.991'))<2 and 2*e/(R-d('.991'))<d('.009')
assert m(d('.599'))<d('1.604') and m(d('.3675'))<d('1.38')
assert F(64,31)<M
U=d('.011')
for b,a,l,p,alpha,lim,z0 in [(15.8,.010,.218,3,.22,.010954,.011),(16.9,.011,.233,3,.24,.011803,.040),(19,.012,.263,3,.27,.013370,.054),(24,.015,.314,3,.32,.017117,.129),(33,.018,.394,3,.40,.023922,.043),(49,.022,.47,4,.24,.038352,.041),(68,.024,.52,4,.27,.052097,.101),(85,.026,.555,4,.28,.064049,.048),(96,.026,.57,4,.29,.071507,.070),(98,.0575,0,4,.401,.079701,0)]:
    b,a,l,alpha,lim,z0=ds(b,a,l,alpha,lim,z0)
    v=d('.991')-a
    D=u*(2*b+d('.02'))
    y=v/2+alpha
    assert y<R
    rho=slow(U-2*e)
    bound=2*e+(1-v)**2+(p*(1-rho)+2*m(y)-2*v+p*D)*D
    assert bound<lim<U
    print('window',float(b),float(bound))
    if not l:
        assert m(1-11*a)<24*a and m(1-(p-2)*alpha/2)<p*alpha
        break
    assert (p-2)*alpha>l+2*e and 22*a>l+2*e
    r=1-sup(F(5))*l/2
    h=1+a+d('.009')+1/M
    assert r>0 and v>1/M and r-r*r/4-M<0
    Z=lambda x:r*x+r*r*(b-x)/4-u*b-M*max(1,x)-32*e*b/R**2
    lo=min(Z(0),Z(h+24*u*b))
    assert lo>z0
    print('Z',float(lo))
    U=l*l/4
f=(M*(1+a+d('.009'))+1)/b+M*24*u+32*e/R**2
qf=(2*u*(b-2)/(b-6)+f)/(1-2/b-24*u)
assert qf<d('.03897')
print('qf',float(qf))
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

print("PASS")

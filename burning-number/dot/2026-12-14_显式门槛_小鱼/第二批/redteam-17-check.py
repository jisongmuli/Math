# Independent exact arithmetic for 2.586 + shifted near-set + rooted loss.
# No imported scripts, network, or third-party packages.
from fractions import Fraction as F
def d(x): return F(str(x))
def ds(*xs): return [d(x) for x in xs]
e=d('.000017')
k=50000000000
E=e+F(1,k)
c=d('2.586')
u=d('2.001')
def check(j,p,a,t,h,lam,F0,L0,C,cut,dm,jnext):
    j,a,t,h,lam,F0,L0,C,cut,dm=ds(j,a,t,h,lam,F0,L0,C,cut,dm)
    M=lambda x:1+j/(1-e-x)
    y=1-(p-2)*a/2
    assert 0<y<1-e and M(y)<cut<p*a
    ma=M(a)
    A=lambda s,m:2*s-a-(ma-s)*(m/(s-a)-1)
    B=lambda s:c*(s-a)+a+ma-s
    diff=A(t,M(t))-M(t)
    assert diff>dm>0 and 0<a<t<1-e
    assert 3<h and u*p<h and M(t)<h
    H=u*p*B(t)/diff
    assert H<h and (t-a)**2/diff<h
    s0=1-lam*e
    P=2*lam/(lam-1)
    assert a<s0<1-e and 0<P-A(s0,P)
    assert lam/(1-e)**2<lam+d('.001')
    assert F0>P*u*p+lam+d('.001')
    f=(P-A(s0,P))*h+u*p*B(1)+lam+d('.001')
    assert f<F0
    ls=1-(2+h+P*h/(s0-a)+u)*E
    assert ls>L0
    cost=(d('2.01')*u+d('1.008')*F0)/L0 if p==3 else (d('1.47')*u+F0)/L0
    assert cost<C and C*E<(d('.0007') if p==3 else d('.0242'))
    jcost=C+d('3.005') if p==3 else d('1.44')*C+d('3.06')
    if jnext is not None: assert jcost*E<d(jnext)
    else: assert jcost<=d('40.91')
    print('cut, gap, H, F, L, C, jnext upper:',*(float(i) for i in (M(y),diff,H,f,ls,cost,jcost*E)))
check(.035,7,.156,.882,166,19.2,107.20,.9900,112,1.09,.1859,.0028)
check(.0028,3,.34,.964,25,8,36.24,.9980,40.7,1.017,.4809,.00075)
check(.00075,3,.335,.982,21.15,7.5,33.51,.9983,37.9,1.0045,.5756,None)
assert d('40.91')*E<d('.001')
assert 530*(d('2.675')*d('40.91')+F(4,3))*E<d('.999')
R=1-e
from math import isqrt
def sq(z): return F(isqrt(int(z*10**70))+1,10**35)
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-235)<d('2.001')*e
for s,bound in [(.599,1.600),(.901,1.9014),(.397,1.407),(.994,2)]:
    s=d(s)
    assert (1-s*s)/(R-s)<d(bound)
U=d('.012')
for b,l,cap0,z0,zH in [(29,.25,.011697,1.664,.069),(38,.318,.015261,1.836,.091),(60,.417,.023987,2.138,.131),(105,.51,.041891,2.662,.310),(160,.57,.063875,3.012,.337),(200,.60,.079934,3.121,.236),(224,.615,.089597,3.141,.135),(235,0,.094034,0,0)]:
    l,cap0,z0,zH=ds(l,cap0,z0,zH)
    D=d('2.001')*e*(2*b+1)
    H=d('2.426')+28*D
    assert 2*e+(d('5.8028')+4*D)*D<cap0<U
    assert 2+14*D<5*d('.8935')-2
    r=1-sq(F(5))*l/2
    Z=lambda x:r*x+r*r*(b-x)/4-D-d('2.065')*max(1,x)-32*e*(2*b+1)/R**2
    assert Z(0)>z0 and Z(H)>zH
    U=l*l/4
h=d('2.426')/235+28*d('2.001')*e
assert (d('1.47')*d('2.001')*e+d('2.065')*h+32*e/R**2)/(1-h)<d('.02416')
assert d('2.94')/R**2+d('2.065')<d('2.065')*d('2.426')
assert d('1.44')*d('.0242')+d('3.06')*e<d('.035')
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
branch(1.47,1,.0242,.052,.03316,.274,.64,.79,2.1168,1.44,3.06,.075,.059,1.249,1.099,.57,2.113,1.34,6.114)
branch(2.01,1.008,.0007,.0015,.0007,.04,.81,.9945,2.01,1.008,3.005,.00154,.00148,1.179,1.0024,.5015,2.003,1.008,6.004)
print('PASS')

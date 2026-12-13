# Independent exact arithmetic for 2.586 + shifted near-set + rooted loss.
# No imported scripts, network, or third-party packages.
from fractions import Fraction as F
def d(x): return F(str(x))
def ds(*xs): return [d(x) for x in xs]
e=d('.000007')
k=540000000000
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
    cost=(d('2.01')*u+d('1.025')*F0)/L0
    assert cost<C and C*E/d('1.025')<d('.001')
    jcost=C+d('3.01')
    if jnext is not None: assert jcost*E<d(jnext)
    else: assert jcost<=d('40.7')
    print('cut, gap, H, F, L, C, jnext upper:',*(float(i) for i in (M(y),diff,H,f,ls,cost,jcost*E)))
check(.032,6,.182,.888,141,19,97.18,.9964,104.1,1.088,.1841,.00075)
check(.00075,3,.335,.98,21.2,8,33.57,.9993,38.5,1.0045,.5746,.0003)
check(.00030,3,.334,.987,20.1,7.5,32.78,.9993,37.68,1.0018,.6092,None)
assert d('2.682')*d('40.7')+d('1.67')<111
assert 610*111*E<d('.475')
print('PASS')


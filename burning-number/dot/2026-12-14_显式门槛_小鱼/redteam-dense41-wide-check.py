# Independent exact arithmetic for 2.586 + shifted near-set + rooted loss.
# No imported scripts, network, or third-party packages.
from fractions import Fraction as F
def d(x): return F(str(x))
def ds(*xs): return [d(x) for x in xs]
e=d('.00001')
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
    cost=(d('2.01')*u+d('1.025')*F0)/L0 if p!=6 else (u+F0)/L0
    assert cost<C and C*E<d('.001')
    jcost=(C if p!=6 else d('2.01')*C)+d('3.01')
    if jnext is not None: assert jcost*E<d(jnext)
    else: assert jcost<=41
    print('cut, gap, H, F, L, C, jnext upper:',*(float(i) for i in (M(y),diff,H,f,ls,cost,jcost*E)))
check(.032,6,.182,.888,141,19,97.21,.9949,99.8,1.088,.1841,.00205)
check(.00205,3,.338,.970,24,8,35.49,.9988,40.5,1.0122,.5107,.00046)
check(.00046,3,.3345,.985,20.5,7.5,33.06,.9990,37.99,1.0028,.5956,None)
assert d('2.682')*41+d('1.67')<112
assert 610*112*E<d('.684')
R=1-e
assert d('.00362')<d('.004')*(1-d('.004')-2*e)
assert d('.9959')<1-d('.004')-2*e
assert d('.062')/d('1.79')+4*e<d('.035')
assert d('1.001')/(R-d('.235')/2)<d('1.135')
assert d('1.562')*d('.002')+d('4.09')*e<d('.0032')
assert d('1.001')/(R-d('.0032')/2)<d('1.003')
print('PASS')


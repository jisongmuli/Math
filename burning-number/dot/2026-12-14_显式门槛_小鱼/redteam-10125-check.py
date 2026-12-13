# Independent exact arithmetic for 2.586 + shifted near-set + rooted loss.
# No imported scripts, network, or third-party packages.
from fractions import Fraction as F
def d(x): return F(str(x))
def ds(*xs): return [d(x) for x in xs]
e=d('.000010125')
k=340000000000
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
check(.031,6,.182,.888,135,19,94.80,.9950,97.3,1.086,.1959,.00205)
check(.00205,3,.338,.970,24,8,35.49,.9988,40.5,1.0122,.5107,.00046)
check(.00046,3,.3345,.985,20.5,7.5,33.06,.9990,37.99,1.0028,.5956,None)
assert d('2.682')*41+d('1.67')<112
assert 610*112*E<d('.692')
R=1-e
assert d('.003621')<d('.004')*(1-d('.004')-2*e)
assert d('.9959')<1-d('.004')-2*e
assert d('.062')/d('1.79')+4*e<d('.035')
assert d('1.001')/(R-d('.235')/2)<d('1.135')
assert d('1.562')*d('.002')+d('4.09')*e<d('.0032')
assert d('1.001')/(R-d('.0032')/2)<d('1.003')
from math import isqrt
def sq(z): return F(isqrt(int(z*10**70))+1,10**35)
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-448)<d('2.001')*e
for s,bound in [(.599,1.600),(.901,1.90125),(.397,1.407),(.995,2),(.9955,2)]:
    s=d(s)
    assert (1-s*s)/(R-s) <= d(bound)
U=d('.005')
for b,l,cap0,z0,zH in [(20,.16,.004843,1.29,.144),(25,.22,.006021,1.47,.204),(50,.39,.011911,1.875,.172),(130,.55,.030816,2.664,.32),(300,.655,.071267,3.102,.155),(448,0,.106793,0,0)]:
    l,cap0,z0,zH=ds(l,cap0,z0,zH)
    D=d('2.001')*e*(2*b+1)
    H=d('2.2')+90*D if b<=50 else d('2.42')+28*D
    assert 2*e+(d('5.8025')+4*D)*D<cap0<U
    if b<=50: assert 2+45*D<d('2.75')
    else: assert 2+14*D<d('2.475')
    r=1-sq(F(5))*l/2
    Z=lambda x:r*x+r*r*(b-x)/4-D-d('2.065')*max(1,x)-32*e*(2*b+1)/R**2
    assert Z(0)>z0 and Z(H)>zH
    U=l*l/4
h=d('2.42')/448+28*d('2.001')*e
assert (d('2.001')*e+d('2.065')*h+32*e/R**2)/(1-h)<d('.012747')
assert d('2.25')*d('.013')+4*e<d('.031')*d('.969')
assert 4*e+(d('.031')**2+d('2.031')*d('.13'))/d('1.839')<d('.145')
assert d('1.013')/(R-d('.345')/2)<d('1.225')
assert 4*e+(d('.031')**2+d('2.031')*d('.039'))/d('1.93')<d('.042')
assert d('1.013')/(R-d('.085')/2)<d('1.06')
assert 4*e+d('.001')/d('1.93')<d('.00056')
assert d('.00056')+2*e+d('2.354')*d('.026')<d('.062')
assert d('.0036')+2*e<d('.003621')
print('PASS')


"""Exact rational checks for sparse-core250.md."""
from fractions import Fraction as F
def f(s):return F(str(s))
def vec(*s):return tuple(map(f,s))
emin,e=vec(.00018,.00025); q=f(2.001)*e; L=160000000
for r,M in [(f(.99),f(2.04)),(f(.976),2)]:
    assert (1-(1-f(2.0005)*e)*r*r)/(1-r)<M
assert (f(2.0005)*L+2/emin)/(L-325)<f(2.001)
assert f(.625)**2<4*f(.1125)
assert f(.62)**2<4*f(.1036)
assert f(.94)**2<4*f(.86)*f(.3416)
assert f(4.583)**2>21 and f(1.11804)**2>F(5,4)
prev=f(.0272)
for delta,b,a,target in [
    (.33,38,.529,.0234),(.31,80,.545,.014),(.24,108,.474,.0075),
    (.18,120,.405,.0051),(.15,130,.370,.0043),(.134,135,.355,.004)]:
    D,a,target=vec(delta,a,target)
    assert D**2>4*prev and F(2,1)<b
    E=q*(2*b+1)
    R=f(.99); M=f(2.04)
    assert R>(f(1.75)+f(1.11804))*D
    assert 2*a+2*R-f(2.78)*D>M+2*E
    assert 4*R-f(5.583)*D>M+2*E
    G=f(2.45)*D;S=1-G/2
    assert S+f(.725)*D>f(2.25)*D and 2*S>a
    t=(G+E)/(2*S-a);d=(1-(12+2*S*t)/b)/(1+t)
    assert d*b>2
    val=0
    for i in range(1,25):
        r=F(i,24)
        y=d-2*r/b
        t1=(G+E)/(2*S-min(a,r))
        g=y*y/(y+2*t1*(d+2*S/b))
        val+=q*(2+2*r-F(1,24))/24/g
    print("core",float(prev),float(d),float(val))
    assert val<target
    prev=target
for U,b,a,G,P,r0,i,m,j,limit,goal in [
    (.004,118,.414,.31,.45,.841,8,6,5,.02972,3.02),
    (.001,278,.45,.155,.45,.92,45,25,4,.00567,2.18)]:
    U,a,G,P,r0,limit,goal=vec(U,a,G,P,r0,limit,goal)
    E=q*(2*b+1)
    assert a>E and (a-E)**2>4*f(2.31)**2*U
    assert (1-a)**2>4*f(1.155)**2*U and G*G>4*f(2.45)**2*U and P>G+E
    D=(f(.976)-a)*(1-q-F(2,b))*b
    r1=r0*D/(D+r0)
    assert r1>2*a and r0+G/2<1 and r1*r1>4*f(2.25)**2*U
    assert r1*(j+F(1,2))>4 and r0*F(3,2)<2
    den=f(1.65)-3*G
    z=(U/f(.35)+f(3.65)*q+(2*a+4*P)*q+G*(2*(j-1)*G/b+2*q))/den
    assert z<limit
    g=lambda h:1-(10+2*j*G)/b-2*q-(1+2*h)*limit
    assert g(i)>0 and g(m)>0
    v=(f(4.002)/(i*m)+f(2.001)/i**2)/g(m)+sum(f(2.001)/g(h)*(F(1,(h-1)**2)-F(1,h*h)) for h in range(2,i+1))
    print('fine',b,float(r1),float(z),float(g(i)),float(v))
    assert v<goal
assert f(3.02)*e<f(.001)
print('PASS')

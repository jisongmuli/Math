"""Rational check for sparse-warm210.md. No tree enumeration."""
from fractions import Fraction as F
def f(s):return F(str(s))
def vec(*s):return tuple(map(f,s))
e=f(.00021);q=f(2.001)*e;r=f(.992);m=f(2.044)
assert (1-(1-f(2.0005)*e)*r*r)/(1-r)<m
assert (1-(1-f(2.0005)*e)*f(.976)**2)/f(.024)<2
L=160_000_000
assert (f(2.0005)*e*L+2)/(L-325)<q
for U,delta,b,goal in [
    (.020004,.282872,35,.0196),(.0196,.280001,43,.018),
    (.018,.268329,66,.014),(.014,.236644,66,.009),
    (.009,.189737,66,.006),(.006,.15492,66,.005)]:
    U,delta,goal=vec(U,delta,goal)
    assert delta*delta>4*U
    G=f(2.45)*delta;s=1-G/2
    assert s>f(2.25)*delta
    peak=0
    for w in range(b,2*b+1):
        E=q*(w+1)
        a=f(2.31001)*delta+E
        if a+f(1.155)*delta>=1:
            a=f(2.34522)*delta+E
            assert 1>E and (1-E)**2>F(47,4)*delta**2
            assert (a-E)**2>F(11,2)*delta**2
            assert min(a+f(.725)*delta,1)>f(2.958)*delta
        else:assert a>f(2.31)*delta+E
        assert a<f(.7)
        c=2*(r-a)/m
        assert c*((1-q)*w-m)>8
        d=c*(1-q-m/w)-2*max(2*c,2*s-a)/w
        assert d*w>2
        val=0
        for i in range(1,25):
            t=F(i,24)
            A=d-2*t/w
            h=(G+E)/(2*s-min(a,t))
            g=A*A/(A+2*h*(d+2*s/w))
            val+=q*(2+2*t-F(1,24))/24/g
        if val>peak:peak=val;pick=w
    print(float(U),pick,float(peak))
    assert peak<goal and peak<dict([(35,f(.019484)),(43,f(.016870)),(66,{f(.018):f(.012878),f(.014):f(.008756),f(.009):f(.005496),f(.006):f(.004106)}.get(U,0))])[b]
for U,b,a,G,P,r0,i,m,j,limit,goal in [
    (.005,83,.398,.347,.42,.82,5,4,5,.04723,4.11),
    (.001,325,.45,.155,.45,.92,50,25,4,.00515,2.16)]:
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
print('PASS')

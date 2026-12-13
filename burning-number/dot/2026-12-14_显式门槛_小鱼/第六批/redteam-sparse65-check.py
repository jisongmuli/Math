# Outward rational audit of redteam-sparse65.md
from fractions import Fraction as F
from math import isqrt
def d(x): return F(str(x))
def sq(x): return F(isqrt(int(x*10**72)),10**36)
def su(x): return sq(x)+F(1,10**36)
a,C,A,b,e,w,L,P,J=map(d,[.04499,.0498,.1275,.969,.000065,.44,.01635,.007,.004])
U=d(2.14)*e
delta=2*su(U)
gamma=d(2.566)*delta
zmax=su(5*U)
h=C-a
sig=b-8*C-4*A-a
assert sig==d(.01561) and 16*C<b and 4*A+a<b
assert 10*A+2*a<2*b and b+gamma/2<1-e
assert 8*C+12*A<2*b and 14*C+6*A+zmax<2*b and 20*C+2*zmax<2*b
assert a>zmax and a>d(1.87)*delta and b+delta/2<1-e
assert delta<d(.02359) and gamma<d(.06053)
assert d(1.6)+su(d(.9324))<d(2.566) and su(F(6))<d(2.566)
assert d(.8)+su(d(.9324))<d(1.766) and d(1.766)*delta<d(.04166)
S=max(su(6*(delta**2+4*h*h))-2*h, d(1.52)*delta+2*(su(h*h+U)-h),
      d(1.6)*delta+2*(su(h*h+d(.9324)*U)-h))
assert S<d(.05285)
print('delta, gamma, S',*[float(x) for x in (delta,gamma,S)])
for co,v,om,low,p1,p2 in [
    (.76,0,1,True,.003950,.002055),
    (.80,.0676,1,True,.003950,.002108),
    (.80,.512,1,False,.004372,.003494),
    (1,.8,1,False,.004787,.004837),
    (1,.8,.44,False,.004502,.004003),
    (0,1,.44,False,.004719,.004817),
]:
    co,v,om,p1,p2=map(d,(co,v,om,p1,p2))
    z=co*delta if co else zmax
    zh=2*co*sq(U) if co else sq(5*U)
    assert 2*a+(5+om)*z<2*A
    assert 2*a+(4+om)*z<2*A
    f=d(.512) if low else 1
    def Q(x):
        assert 0<x<=2*A
        val=(su(x*x+4*f*delta*delta)-x)/2
        if low: val=max(val,d(.234)*delta*su(f))
        return val
    x1=x2=0
    for i,pi in enumerate([F(1,2),F(1,4),F(1,8),F(1,8)],1):
        t=2*A-2*a-(i+om-(2 if i==4 else 0))*z
        x1+=pi*(Q(t)+Q(t+om*zh))/2
        if i>1: x2+=pi*Q(2*A-2*a-(i+1+om)*z)
    assert x1<p1 and x2<p2
    p=max(p1,p2)
    g=z/8+(1-v)*U/(om*zh)+p
    h2=z/4+(1-v)*U/(2*om*zh)+2*p
    assert g<d(.01396) and h2<d(.01627)
    print('P1,P2,T1,T2',*[float(x) for x in (x1,x2,g,h2)])
assert d(.512)/(F(9,2)-d(.512)/F(9,2))<d(.234)*sq(d(.512))
assert d(.01396)+zmax<d(.04166)
B0,B1,B2=map(d,[.02359,.04166,.05285])
assert B0<=2*L and B0<=3*L-2*P and B1<=3*L-P and B2<=3*L+J
assert B0<=4*L-2*P-J and B1<=4*L-P-J
assert gamma<=4*L-J and gamma<=5*L-2*P-J
assert 2*a+gamma<=10*L and gamma<=7*L-2*P-J
for j,fee in enumerate((B0,B1,B2)):
    assert 2*a+fee-sig<=7*L+P*j
    assert 2*a+fee<=8*L+P*j
assert a+gamma<=7*L
assert (a-L)*(F(1,220)-F(2,10**9))>d(2.001)*e
print('PASS')

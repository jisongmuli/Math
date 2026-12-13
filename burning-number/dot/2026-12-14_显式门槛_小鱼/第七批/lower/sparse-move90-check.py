"""Rational outward bounds for sparse-move90.md. No tree enumeration."""
from fractions import Fraction as F
from math import isqrt
def R(x):
    n = isqrt(x.numerator*10**24//x.denominator)
    y = F(n+1,10**12)
    assert y*y>x
    return y
e=F('.00009')
a=F('.05349')
A=F('.146')
d=2*R(F('2.1')*e)
xlast=R(F(5))/2
assert a> d*xlast and a+F('.725')*d/2> F('2.25')*d
assert a+4*A<F('.9663')
assert 14*a+8*A<2*F('.9663')
assert 16*a<F('.9663')
assert 2*A<=2*F('.2359')
assert 2*A+d<1
assert F('.03045')>F('2.001')*e*169+F(1,10_000_000)

def charge(c,v,w,m):
    z=c*d
    # U_+/z=d(1-v)/(4c), increasing in d
    t=(1-v)*d/(4*c*w)
    q=lambda x:(R(x*x+4*d*d)-x)/2
    p=[0,F(1,2),F(1,4),F(1,8),F(1,8)]
    x=lambda i:m-2*a-(i+w)*z
    assert x(4)>0
    p1=sum(p[i]/2*(q(x(i))+q(x(i)+w*z)) for i in range(1,5))
    p2=sum(p[i]*q(x(i+1)) for i in range(2,5)) if m==2*A else F(0)
    if m==2*A:assert x(5)>0
    P=max(p1,p2)
    l1=z/8+t+P
    l2=(z+l1)/2
    l3=z/4+t/2+2*P if m==2*A else F(0)
    return x(4),l1,l2,l3
base=[(F('.725'),F(0)),(F('.78'),F('.22')),(F('.8'),F('.30'))]
for c,v in base+[(xlast,F(1))]:
    r=charge(c,v,F('.7'),2*A)
    print('long',float(c),*[float(t) for t in r])
    assert max(r[1:])<F('.02238')
def readv(s):return list(map(F,s.split()))
rows=[
   (F('.725'),F('.92'),*readv('.2359 .9663 1')),
   tuple(readv('.92 1.03 .2359 .9663 .5')),
   tuple(readv('1.03 1.07 .2359 .9663 .38')),
   tuple(readv('1.07 1.08 .23625 .96655 .34')),
   tuple(readv('1.08 1.089 .2365 .9667 .31')),
   tuple(readv('1.089 1.1 .2368 .9669 .27')),
   (F('1.1'),xlast,*readv('.2372 .9672 .23'))]
bounds=[
 '.023037 .020907 .020895',
 '.023037 .017918 .022493',
 '.023037 .017028 .022908',
 '.023022 .016413 .022962',
 '.023028 .016241 .022996',
 '.023029 .016063 .023008',
 '.023 .015745 .022995']
for i,(lo,hi,m,b,w) in enumerate(rows):
    pts=([*base] if i==0 else [(lo,F('.8')*lo*lo)])+[(hi,min(F(1),F('.8')*hi*hi))]
    vals=[charge(c,v,w,m) for c,v in pts]
    # 2c+sqrt(1-.8c^2) decreases from c>=1.07 onward
    gamma=d*(F('2.45') if i<3 else 2*lo+R(1-F('.8')*lo*lo))
    sigma=b-9*a-2*m
    assert 0<sigma<a and b+gamma/2<1
    l7=(2*a+gamma-sigma)/7
    assert max(gamma/3,(2*a+gamma)/8,gamma/7)<F('.02246')
    l1=max(z[1] for z in vals)
    l2=max(z[2] for z in vals)
    print(i+1,'margin,gamma,l7,l1,l2',*[float(t) for t in (min(z[0] for z in vals),gamma,l7,l1,l2)])
    assert all(v<ub<=F('.02304') for v,ub in zip((l7,l1,l2),readv(bounds[i])))
print('PASS')

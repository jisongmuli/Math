# Rational check for redteam-160.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('0.00016')
k=3*10**8
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('0.0181')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-90)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('0.018')
for b,p,a,l,pc,alpha,lim,z0,z,g,iv in [
    [8.35,24,0.0124,0.271,3,0.2715,0.0179543,0.0021,0.30299,0.187658,[]],
    [8.52,24,0.0128,0.281,3,0.2815,0.0183435,0.00344,0.31417,0.183295,[]],
    [9.01,22,0.0152,0.303,3,0.3035,0.0195367,0.00273,0.33877,0.170518,[]],
    [10.37,20,0.0185,0.332,3,0.3325,0.022591,0.00067,0.37119,0.151186,[[0.25762,0.62881]]],
    [12.09,18,0.024,0.382,3,0.3825,0.0274835,0.00093,0.42709,0.13416,[[0.14582,0.57291]]],
    [16.02,18,0.0271,0.433,3,0.4335,0.0364064,0.00123,0.48411,0.106923,[[0.1,0.51589]]],
    [20.12,16,0.0334,0.466,3,0.4665,0.04619,0.00185,0.52101,0.087935,[[0.12,0.47899]]],
    [23.26,16,0.0347,0.484,3,0.4845,0.0534034,0.00021,0.54113,0.078259,[[0.13,0.45887]]],
    [25.15,16,0.0353,0.493,3,0.4935,0.0577864,0.00105,0.5512,0.073639,[[0.13,0.4488]]],
    [26.07,16,0.0356,0.497,3,0.4975,0.0599238,0.00151,0.55567,0.07163,[[0.14,0.44433]]],
    [24.55,17,0.0626,0,3,0.5007,0.0615,0,0,0,[]],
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
    A=2*mid-2*v+pc*D
    t=min(alpha,2*R-3*alpha)
    assert 0<t<=alpha<v
    T=lambda x:2*e+((1-v+x)**2+max(0,1-v-x)**2)/2+(pc+A)*D
    Aa=min(A,((alpha-t)*A+2*T(t)+(T(0) if 3*alpha>R else 0))/alpha)
    bound=2*e+(1-v)**2+(pc*(1-rho)+Aa)*D
    assert bound<lim<U
    print('window',float(b),float(bound))
    if not l:
        for n,f in [(p,a),(pc,alpha)]:
            assert n*f<2 and (n-1)*f-1>2*e/((n-2)*f/2-e)>0
        break
    assert (pc-2)*alpha>l+2*e and (p-2)*a>l+2*e
    z,g=ds(z,g)
    r=1-z
    assert z*z>=5*l*l/4 and 0<z<1 and 2*a+l<=1-g and a<R-l/2
    ext=[]
    for a1,b1 in iv:
        a1,b1=ds(a1,b1)
        assert 0<=a1<b1<=r
        ext.extend([(a1,b1),(a1+z,b1+z)])
    ext.sort()
    for i in range(1,len(ext)): assert ext[i-1][1]<=ext[i][0]
    L0=d('1.2')
    assert r*r/2/L0>=g
    for ell in [L0,2]:
        V=r*r/2
        for a1,b1 in iv:
            a1,b1=ds(a1,b1)
            V+=(b1-a1)*z-(max(0,z-a1)**2-max(0,z-b1)**2)/2-l*l*(b1-a1)/2*(1/(ell-a1)+1/(ell-b1))
        if not iv:
            aa=max(z,r-z)
            assert z<=aa<r<=aa+z and 3*r-z<2*L0
            F0=lambda t:2*z*t+max(0,2*z-t)**2/2
            V+=F0(r)-F0(aa)-l*l*(r-aa)/2*(1/(ell-aa-z/2)+1/(ell-r-z/2)+1/(ell-aa+z)+1/(ell-r+z))
            if r-2*z>d('.05'):
                yy=d('.05'); xx=r-2*z
                assert 0<yy<xx<z and 4*r-3*z<2*L0
                V+=(xx*xx-yy*yy)/2-l*l*(xx-yy)/2*(1/(ell-yy)+1/(ell-xx))
        assert V>=g*ell
    h=1-32*e-a
    d0=1+c-l-a
    assert r>0 and 0<d0<v and d0+a<R-l/2
    assert 1-g-M+h<0
    assert 1+a+c>=h and g-u*(1+(b-2)/(b-6))-d('16.5')*e/R**2-p*u*(M+4+2*p*D)>0
    phi=lambda x: x*x/2 if x<=h else h*x-h*h/2
    lo=100
    L=b
    for t in (0,d0,v):
        H=min(1+t+a+c,2*t+2*a+l)+p*u*L
        Y=H-2*t
        assert Y>=0 and L>H
        V=H-p*u*L+g*(L-H)-u*L*(1+(b-2)/(b-6))-1-M*(H-t)+phi(H)-phi(2*t)-Y*p*u*L-d('16.5')*e*L/R**2
        lo=min(lo,V)
    assert lo>z0
    print('Z',float(lo))
    U=l*l/4
h=1-32*e-a
W=1+a+c
assert M>h+W and m(a)<W
f=(1+h*h/4+(M-2*h-a)*W)/b+(M-h+W+p*D)*p*u+d('16.5')*e/R**2
qf=(2*u*(b-2)/(b-6)+f)/(1-2/b-p*u)
assert qf<d('.079481')
print('qf',float(qf))

# redteam-crossing.md, independent endpoint arithmetic
e=d('.00018')
assert d('.19')-e>d('.1898')>d('.25')*d('.75')
assert 2*d('.1898')>d('.379') and 2-2*e-F(2,1)/d('1.4')>d('.57')
for x in ds(.12,.82): assert x*(1-x)>d('.08')*(1+x)+4*e
assert d('.84')*d('1.82')*(d('2.68')-4*e)>4
for B in ds(.31,.5):
    assert (1-B-d('.08'))*d('1.82')*(d('2.18')+B-4*e)>4*(1-B)
assert d('1.82')*(1-d('.08')/d('.69'))>d('1.60')
assert d('.16')/d('.69')<d('.232') and 4/(d('2.5')-4*e)<d('1.601')
assert d('.758')-d('.09')-d('.31')-d('1.5')*d('.232')>0
assert d('.60')*(d('.758')-d('.09')-d('.31'))-d('.21')*d('.232')>d('.16')
for a0 in ds(0,.49):
    assert 2-4/(2+a0-4*e)>-d('.001')+d('.799')*a0
for C,D in [ds(.6,.379),ds(.399,.57)]:
    assert min((C-x)*(D+x-B)+(1-D-x)*(-d('.001')-d('.201')*x+d('.799')*B)-d('.08')*(2-x) for B in ds(0,.31) for x in ds(0,.18))>d('.00338')
print('PASS')

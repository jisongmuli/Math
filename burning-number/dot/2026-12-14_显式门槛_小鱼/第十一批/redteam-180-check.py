# Rational check for redteam-180.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('0.00018')
k=3*10**8
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('0.0191')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-90)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('0.020004')
for b,p,a,l,pc,alpha,lim,z0,z,g,iv in [
    [8.65,23,0.0136,0.285,3,0.2855,0.0199453,0.0016,0.31864,0.181529,[]],
    [8.71,21,0.0154,0.291,3,0.2915,0.0202394,0.00149,0.32535,0.178719,[]],
    [8.99,21,0.0159,0.301,3,0.3015,0.0209069,0.00115,0.33653,0.172362,[]],
    [9.69,20,0.0175,0.313,3,0.3135,0.0225837,0.00059,0.34995,0.161428,[]],
    [10.43,19,0.0194,0.329,3,0.3295,0.0243935,0.00138,0.36784,0.151868,[[0.26432,0.63216]]],
    [11.07,18,0.0221,0.353,3,0.3535,0.0269611,0.00178,0.39467,0.145336,[[0.21066,0.60533]]],
    [12.64,18,0.0243,0.388,3,0.3885,0.0309308,0.00106,0.4338,0.131397,[[0.1324,0.5662]]],
    [15.04,16,0.0302,0.422,3,0.4225,0.0372878,0.00015,0.47182,0.113207,[[0.1,0.52818]]],
    [17.83,16,0.032,0.447,3,0.4475,0.0441533,0.00148,0.49977,0.098779,[[0.11,0.50023]]],
    [19.97,15,0.0357,0.463,3,0.4635,0.0497889,0.00111,0.51765,0.089605,[[0.12,0.48235]]],
    [21.08,14,0.0393,0.471,3,0.4715,0.0529318,0.00062,0.5266,0.085189,[[0.12,0.4734]]],
    [21.97,14,0.0398,0.476,3,0.4765,0.0551929,0.00167,0.53219,0.082476,[[0.13,0.46781]]],
    [21.9,14,0.0434,0,3,0.5008,0.0559,0,0,0,[]],
    [23.5,18,0.0589,0,3,0.5008,0.062,0,0,0,[]],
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
    T=lambda x:2*e+((1-v+x)**2+max(0,1-v-x)**2)/2+(pc*alpha+A)*D
    Aa=min(A,((alpha-t)*A+2*T(t)+(T(0) if 3*alpha>R else -A*D))/alpha)
    assert rho>1-v and rho>2*e and pc*D>4*e
    bound=4*e*rho+(1-v)**2+(pc*(1-rho)+Aa)*D
    assert bound<lim<U
    print('window',float(b),float(bound))
    if not l:
        for n,f in ([(p,a),(pc,alpha)] if p==18 else [(pc,alpha)]):
            assert n*f<2 and (n-1)*f-1>2*e/((n-2)*f/2-e)>0
        if p==14: 
            assert (p-2)*a>d('.52')+2*e
            U=d('.0676')
        h=1-32*e-a
        W=1+a+c
        assert M>2 and a<d('.25') and p*D<1
        B=p*u*b
        J1=1+(M-2)*h/2+(M-1+B)**2/4+B
        J2=1+(M-h-1)*(W+B)+h*h/8+B*(1+W+B)
        qf=(2*u*(b-2)/(b-6)+max(J1,J2)/b+d('16.5')*e/R**2)/(1-2/b-p*u)
        assert qf<d('.07961')
        print('qf',float(qf))
        continue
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

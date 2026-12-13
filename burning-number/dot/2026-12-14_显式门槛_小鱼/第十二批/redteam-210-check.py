# Rational check for redteam-210.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('0.00021')
k=3*10**8
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('0.0207')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-90)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('.024')
pc=3
for b,p,a,l,alpha,z,g,pat,lim,z0 in [
    [10.97,18,0.0221,0.352,0.3526,0.39355,0.148697,["1111","1111","1111","1111","2211"],0.023945,0.00377],
    [12.71,16,0.03,0.419,0.4196,0.46846,0.127453,["0111","0111","2111","2211","2222"],0.030807,0.00178],
    [16.55,15,0.0362,0.47,0.4706,0.52548,0.09934,["0011","0011","0211","0221","2222"],0.043247,0.00067],
    [19.65,13,0.0451,0.495,0.4956,0.55343,0.084045,["0001","0011","0211","0221","2222"],0.054322,0.00021],
    [21.2,13,0.0458,0.503,0.5036,0.56238,0.078844,["0001","0011","0211","0221","2222"],0.059835,0.00089],
    [21.52,13,0.046,0.505,0.5056,0.56461,0.077832,["0001","0011","0021","0221","2222"],0.061193,0.00019],
    [22.16,12,0.0511,0.51,0.501,0.5702,0,[],0.06355,0],
    [22.2,12,0.0527,0.526,0.501,0.58809,0,[],0.06461,0],
    [22.58,13,0.0524,0.575,0.501,0.64287,0,[],0.06767,0],
    [24.16,16,0.0668,0,0.501,0,0,[],0.07502,0],
]:
    b,a,l,alpha,z,g,lim,z0=ds(b,a,l,alpha,z,g,lim,z0)
    v=1-c-a
    Lm=2*b+d('.02')
    D=u*Lm
    y=v/2+alpha
    assert y<R and Lm<90
    rho=slow(U-2*e)
    mid=m(y)
    if l and y<=R-l/2: mid=min(mid,2*y+l)
    A=2*mid-2*v+pc*D
    t=min(alpha,2*R-3*alpha)
    assert 0<t<=alpha<v
    T=lambda x:2*e+((1-v+x)**2+max(0,1-v-x)**2)/2+(pc*alpha+A)*D
    Aa=min(A,((alpha-t)*A+2*T(t)+(T(0) if 3*alpha>R else -A*D))/alpha)
    assert rho>1-v and rho>2*e and D>4*e and alpha>4*D
    if l:
        assert z*z>=5*l*l/4 and 0<z<1 and (p-2)*a>l+2*e
    if pat:
        assert alpha>l+2*e
    else:
        for n,f in ([(p,a),(pc,alpha)] if not l else [(pc,alpha)]):
            assert n*f<2 and (n-1)*f-1>2*e/((n-2)*f/2-e)>0
    gate=min(3*(1-rho),1-rho+2*(z+4*D)) if l else 3*(1-rho)
    bound=4*e*rho+(1-v)**2+(gate+Aa)*D
    assert bound<lim<U
    print('window',float(b),float(bound))
    h=1-32*e-a; W=1+a+c
    assert M>2 and a<d('.25') and p*D<1
    if pat:
        r=1-z; lo=max(0,r-z);step=(r-lo)/4
        assert r*r/2>=g and 2*a+l<1-g and a<R-l/2
        assert len(pat)==5
        for i,line in enumerate(pat):
            assert len(line)==4
            for ell in (1+F(i,5),1+F(i+1,5)):
                V=r*r/2
                for j,typ in enumerate(line):
                    if typ=='0': continue
                    assert typ in ('1','2')
                    aux=(lambda x:l*l/x) if typ=='1' else (lambda x:4/(4*R-x)-x)
                    x=lo+j*step; y=x+step
                    V+=z*step-(max(0,z-x)**2-max(0,z-y)**2)/2-step*(aux(ell-x)+aux(ell-y))/2
                assert V>=g*ell
        vals=[]
        for L in (b,Lm):
            B=p*u*L;A0=M-2+2*g;C=M-1+g+B-h
            assert C>0
            Dg=max((C+h)**2/4,A0*h/2+max(0,C+h-(A0+h)/2)**2/2,
                   C*(W+B)+max(0,A0-C+h)**2/8,
                   C*(W+B)+max(0,A0-C)*v)
            Z=g*L-B-u*L*(1+(b-2)/(b-6))-1-d('16.5')*e*L/R**2-Dg
            vals.append(Z)
            assert Z>z0
        print('gap',float(min(vals)))
    else:
        B=p*u*b
        J1=1+(M-2)*h/2+(M-1+B)**2/4+B
        J2=1+(M-h-1)*(W+B)+h*h/8+B*(1+W+B)
        qf=(2*u*(b-2)/(b-6)+max(J1,J2)/b+d('16.5')*e/R**2)/(1-2/b-p*u)
        assert qf<d('.07983')
        print('qf',float(qf))
    U=l*l/4
# redteam-crossing.md, independent endpoint arithmetic
e=d('.00021')
assert d('.19')-e>d('.1897')>d('.25')*d('.75')
assert 2*d('.1897')>d('.379') and 2-2*e-F(2,1)/d('1.4')>d('.57')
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

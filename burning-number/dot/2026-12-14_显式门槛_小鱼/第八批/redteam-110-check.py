# Rational check for redteam-110.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('.000110')
k=10**9
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('.015')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-90)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('.01399')
for b,p,a,l,pc,alpha,lim,z0,z,g,iv in [
    [9.5,28,0.011,0.282,3,0.283,0.013972,0.001,0.31529,0.158324,[[0.36942,0.68471],[0.05,0.05413]]],
    [11.3,24,0.016,0.33,3,0.331,0.016707,0.002,0.36896,0.137314,[[0.26208,0.63104]]],
    [14.6,20,0.022,0.387,4,0.194,0.027197,0.0051,0.43268,0.110983,[[0.13464,0.56732]]],
    [19.6,16,0.032,0.447,4,0.224,0.036826,0.0036,0.49977,0.086286,[[0.11,0.50023]]],
    [26.5,16,0.036,0.498,4,0.25,0.049443,0.0022,0.55679,0.067736,[[0.14,0.44321]]],
    [33,16,0.038,0.528,4,0.265,0.06127,0.0042,0.59033,0.057115,[[0.16,0.40967]]],
    [37.2,16,0.039,0.54,4,0.271,0.069014,0.001,0.60374,0.05201,[[0.16,0.39626]]],
    [42,17,0.0626,0,3,0.5005,0.070001,0,0,0,[]],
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
    L0=d('1.45')
    assert r*r/2/L0>=g
    for ell in [L0,2]:
        V=r*r/2
        for a1,b1 in iv:
            a1,b1=ds(a1,b1)
            V+=(b1-a1)*z-(max(0,z-a1)**2-max(0,z-b1)**2)/2-l*l*(b1-a1)/2*(1/(ell-a1)+1/(ell-b1))
        assert V>=g*ell
    h=1-32*e-a
    d0=1+c-l-a
    assert r>0 and 0<d0<v and d0+a<R-l/2
    assert 1-g-M+h<0
    assert 1+a+c>=h and g-u*(1+(b-2)/(b-6))-32*e/R**2-p*u*(M+4+2*p*D)>0
    phi=lambda x: x*x/2 if x<=h else h*x-h*h/2
    lo=100
    L=b
    for t in (0,d0,v):
        H=min(1+t+a+c,2*t+2*a+l)+p*u*L
        Y=H-2*t
        assert Y>=0 and L>H
        V=H-p*u*L+g*(L-H)-u*L*(1+(b-2)/(b-6))-1-M*(H-t)+phi(H)-phi(2*t)-Y*p*u*L-32*e*L/R**2
        lo=min(lo,V)
    assert lo>z0
    print('Z',float(lo))
    U=l*l/4
h=1-32*e-a
W=1+a+c
assert M>h+W and m(a)<W
f=(1+h*h/2+(M-2*h-a)*W)/b+(M-h+W+p*D)*p*u+32*e/R**2
qf=(2*u*(b-2)/(b-6)+f)/(1-2/b-p*u)
assert qf<d('.054')
print('qf',float(qf))
K,eta,z0,z2,s=ds(.054,.125,.382,.17,.59)
assert 2*K+4*e<eta*(1-eta)
C=(1+eta)/(1-eta-2*e)
assert 1/(1-K)<d('1.8') and C*(1+eta)<d('3.6') and (1+C)*(1+eta)/2<d('1.8') and 1+C<d('3.16')
G=lambda t:4*e+(eta**2+(2+eta)*t)/(2-eta-t)
assert 2*G(K)<z0*z0
for j in range(10):
    lo,hi=j*K/10,(j+1)*K/10
    assert G(lo+(2*K-2*lo)/d('.32'))+sup(2*G(hi))<d('.650')
z=z0
for z1 in ds(.23,.183,.172,.17):
    assert G(2*K/(1-z))<z1
    z=z1
T=2*K/(1-z2)
A=eta/(2-eta-T)
C0=(2+eta)/(2-eta-T)
assert (1+K)/(R-(d('.32')+z2)/2)<d('1.397') and 2-eta-T-d('1.397')>d('.34')
Y=lambda w:4*e+2*K*max(1/w,C0/(1-z2))
w=d('.34')
for w1 in ds(.55,.63):
    assert 2-eta-T-1/(R-Y(w)/2)>w1
    w=w1
assert Y(w)<d('.172')<2*s-1 and 1/(R-Y(w)/2)<d('1.095')<2*s
C1=C0/(1-A)
cc=[1+C1,max((C1+2*s-1)/(1-z2),s*(1+C1)/(1-z2),1/((1-A)*w)),2+4/(1-A)]
print('double coefficients',*[float(x) for x in cc])
assert all(x<y for x,y in zip(cc,ds(2.313,1.798,6.31)))
assert d('1.8')*K+d('3.16')*e<d('.10')
print('PASS')

# Rational check for redteam-90.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('.000090')
k=10**9
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('.0136')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-80)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('.01399')
for b,p,a,l,pc,alpha,lim,z0,z,g,iv in [
    [8.8,24,0.012,0.243,3,0.244,0.013906,0.0046,0.27169,0.169667,[[0.45662,0.72831],[0.03,0.18493]]],
    [9.2,28,0.011,0.264,3,0.265,0.01473,0.0058,0.29517,0.16208,[[0.40966,0.70483],[0.04,0.11449]]],
    [10.6,24,0.015,0.321,3,0.322,0.0174,0.0022,0.35889,0.141731,[[0.28222,0.64111]]],
    [15.3,20,0.023,0.402,3,0.403,0.025685,0.0037,0.44945,0.104519,[[0.1011,0.55055]]],
    [23.3,16,0.035,0.483,3,0.484,0.039895,0.0012,0.54002,0.072959,[[0.13,0.45998]]],
    [32.4,16,0.038,0.531,4,0.266,0.057323,0.0040,0.59368,0.055816,[[0.16,0.40632]]],
    [40,16,0.04,0.552,4,0.277,0.069428,0.0031,0.61716,0.047172,[[0.17,0.38284]]],
    [44.1,16,0.041,0.561,4,0.281,0.075907,0.0023,0.62722,0.043727,[[0.18,0.37278]]],
    [40,18,0.077,0,4,0.401,0.07802,0,0,0,[]],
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
    bound=2*e+(1-v)**2+(pc*(1-rho)+2*mid-2*v+pc*D)*D
    assert bound<lim<U
    print('window',float(b),float(bound))
    if not l:
        assert m(1-(p-2)*a/2)<p*a and m(1-(pc-2)*alpha/2)<pc*alpha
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
assert qf<d('.05385')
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

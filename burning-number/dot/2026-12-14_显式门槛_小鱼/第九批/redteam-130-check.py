# Rational check for redteam-130.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('.0001301')
k=9*10**8
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('.0163')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-90)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('.01399')
for b,p,a,l,pc,alpha,lim,z0,z,g,iv in [
    [8.03,26,0.0104,0.249,3,0.2494,0.013982,0.0021,0.2784,0.196784,[]],
    [8.84,26,0.0122,0.291,3,0.2914,0.015491,0.0027,0.32535,0.175058,[]],
    [11.58,20,0.0191,0.342,3,0.3424,0.021063,0.0023,0.38237,0.136246,[]],
    [15.81,18,0.0251,0.4,3,0.4004,0.029021,0.001,0.44722,0.105367,[[0.10556,0.55278]]],
    [21.35,16,0.0327,0.457,3,0.4574,0.039747,0.0013,0.51095,0.082472,[[0.12,0.48905]]],
    [27.89,16,0.0358,0.5,3,0.5004,0.052112,.00005,0.55902,0.067056,[[0.14,0.44098]]],
    [31.61,16,0.0371,0.518,3,0.5184,0.061498,0.001,0.57915,0.061074,[[0.15,0.42085]]],
    [33.18,16,0.0375,0.524,3,0.5244,0.066156,0.0006,0.58585,0.0589,[[0.15,0.41415]]],
    [33.3,16,0.0668,0,3,0.5008,0.0672,0,0,0,[]],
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
    L0=d('1.45') if iv else d('1.30')
    assert r*r/2/L0>=g
    for ell in [L0,2]:
        V=r*r/2
        for a1,b1 in iv:
            a1,b1=ds(a1,b1)
            V+=(b1-a1)*z-(max(0,z-a1)**2-max(0,z-b1)**2)/2-l*l*(b1-a1)/2*(1/(ell-a1)+1/(ell-b1))
        if not iv:
            aa=max(z,r-z)
            assert z<=aa<r<=aa+z
            F0=lambda t:2*z*t+max(0,2*z-t)**2/2
            V+=F0(r)-F0(aa)-l*l*(r-aa)/2*(1/(ell-aa-z/2)+1/(ell-r-z/2)+1/(ell-aa+z)+1/(ell-r+z))
            if l==d('.249'):
                yy=d('.05'); xx=r-2*z
                assert 0<yy<xx<z and 4*r-3*z<2*L0
                V+=(xx*xx-yy*yy)/2-l*l*(xx-yy)/2*(1/(ell-yy)+1/(ell-xx))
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
M=d('2.096')
assert F(44,21)<M
h=1-22*e-a
W=1+a+c
assert M>h+W and m(a)<W
f=(1+h*h/4+(M-2*h-a)*W)/b+(M-h+W+p*D)*p*u+22*e/R**2
qf=(2*u*(b-2)/(b-6)+f)/(1-2/b-p*u)
assert qf<d('.060')
print('qf',float(qf))
K,eta,z0,z2,s=ds(.060,.141,.41,.202,.605)
assert 2*K+4*e<eta*(1-eta)
C=(1+eta)/(1-eta-2*e)
assert 1/(1-K)<d('1.8') and C*(1+eta)<d('3.6') and (1+C)*(1+eta)/2<d('1.8') and 1+C<d('3.16')
G=lambda t:4*e+(eta**2+(2+eta)*t)/(2-eta-t)
assert 2*G(K)<z0*z0
for j in range(40):
    lo,hi=j*K/40,(j+1)*K/40
    assert G(lo+(2*K-2*lo)/d('.38'))+sup(2*G(hi))<d('.62')
z=z0
for z1 in ds(.28,.229,.21,.204,.202):
    assert G(2*K/(1-z))<z1
    z=z1
T=2*K/(1-z2)
A=eta/(2-eta-T)
C0=(2+eta)/(2-eta-T)
assert (1+K)/(R-(d('.38')+z2)/2)<d('1.496') and 2-eta-T-d('1.496')>d('.21')
Y=lambda w:4*e+2*K*max(1/w,C0/(1-z2))
w=d('.21')
for w1 in ds(.30,.45,.54,.58,.59):
    assert 2-eta-T-1/(R-Y(w)/2)>w1
    w=w1
assert Y(w)<d('.205')<2*s-1 and 1/(R-Y(w)/2)<d('1.115')<2*s
C1=C0/(1-A)
cc=[1+C1,max((C1+2*s-1)/(1-z2),s*(1+C1)/(1-z2),1/((1-A)*w)),2+4/(1-A)]
print('double coefficients',*[float(x) for x in cc])
assert all(x<y for x,y in zip(cc,ds(2.37,1.99,6.37)))
assert d('1.99')*K+d('3.19')*e<d('.12')
print('PASS')

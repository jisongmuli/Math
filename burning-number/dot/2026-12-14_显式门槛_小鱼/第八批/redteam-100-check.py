# Rational check for redteam-100.md.
from fractions import Fraction as F
from math import isqrt
def d(v): return F(str(v))
def ds(*args): return tuple(d(x) for x in args)
def slow(y): return F(isqrt(int(y*10**70)),10**35)
def sup(y): return slow(y)+F(1,10**35)
e=d('.000100')
k=10**9
R=1-e
u=d('2.001')*e
M=d('2.065')
m=lambda t:(1-t*t)/(R-t)
c=d('.0143')
assert ((R**-2-1)*(k-2)+2/R**2)/(k-2-90)<u
assert m(1-c)<2 and 2*e/(c-e)<c
assert F(64,31)<M
U=d('.01399')
for b,p,a,l,pc,alpha,lim,z0,z,g,iv in [
    [8.9,28,0.01,0.243,3,0.244,0.013947,0.0018,0.27169,0.169667,[[0.45662,0.72831],[0.03,0.18493]]],
    [9.2,28,0.011,0.261,3,0.262,0.014718,0.0011,0.29181,0.162951,[[0.41638,0.70819],[0.04,0.12457]]],
    [9.9,24,0.014,0.303,3,0.304,0.016659,0.0007,0.33877,0.150767,[[0.32246,0.66123]]],
    [12.8,24,0.017,0.36,3,0.361,0.022796,0.0012,0.4025,0.123105,[[0.195,0.5975]]],
    [17.6,20,0.024,0.426,4,0.214,0.032078,0.008,0.47629,0.094576,[[0.1,0.52371]]],
    [24.2,16,0.035,0.486,4,0.244,0.045021,0.0056,0.54337,0.0719,[[0.13,0.45663]]],
    [31.3,16,0.038,0.525,4,0.263,0.05799,0.0034,0.58697,0.058454,[[0.15,0.41303]]],
    [37.4,16,0.039,0.543,4,0.272,0.068751,0.0021,0.6071,0.050758,[[0.17,0.3929]]],
    [39.8,16,0.04,0.549,4,0.275,0.072902,0.0001,0.61381,0.04835,[[0.17,0.38619]]],
    [41.1,16,0.04,0.552,4,0.277,0.075241,.00006,0.61716,0.047172,[[0.17,0.38284]]],
    [39.6,15,0.0715,0,3,0.5005,0.07599,0,0,0,[]],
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
    if l: mid=min(mid,2*y+l*l/(8*min(v/2,R-y)))
    bound=2*e+(1-v)**2+(pc*(1-rho)+2*mid-2*v+pc*D)*D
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

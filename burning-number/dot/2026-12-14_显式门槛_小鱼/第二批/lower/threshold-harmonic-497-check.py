"""Exact rational checks for threshold-harmonic-497.md. No tree enumeration."""
from fractions import Fraction as F
def vec(s):
    return tuple(map(F,s.split()))
def log_bounds(x):
    # For 1 <= y < 2, ln(y) = 2*atanh((y-1)/(y+1)).
    def core(y):
        t=(y-1)/(y+1)
        assert 0<=t<=F(1,3)
        n=16
        l=2*sum(t**(2*j+1)/(2*j+1) for j in range(n))
        return l,l+2*t**(2*n+1)/((2*n+1)*(1-t*t))
    r=0
    while x>=2:
        x/=2
        r+=1
    while x<1:
        x*=2
        r-=1
    u,v=core(x)
    a,b=core(F(2))
    return u+min(r*a,r*b), v+max(r*a,r*b)
D,K=100000,39_000_000_000
al,lam,a=vec('.511 1.02 .9552')
z=vec('.3009 .07695 .02174 .007122 .0028744 .0012541 .00027355 .00027355')
x=vec('1 .58 .245 .0905 .0312 .0104 .00344 .00108 .00338')
h=vec('.11961735 .02885573 .00751290 .00206504 .00067866 .00034056 .00022886 .00000080')
B,C=vec('1.2675 4.8604')
assert al**2*K>(D+1)**2
assert (al-F('.51099'))**2*K>1
assert B/F('.51099')+C*al+F(1,197000)<F('4.965')<F('4.97')
assert F('4.97')**2<K*F('.00003')**2
assert 4*B*C*K>900000**2
assert F('4.965')**2<39_500_000_001*F('.00002499')**2
assert log_bounds(1/z[-1])[1]<9
assert D*z[-1]>=24
assert D*x[-1]==338
assert F(10,512)*x[-1]<F(9,D) and F(10,512)<F(9,338)
assert all(z[i]>=z[i+1] for i in range(7))
a0=sum(H*log_bounds(1/Z)[0]-2*H/(D*Z) for H,Z in zip(h,z))
a1=sum(H*log_bounds(1/Z)[1] for H,Z in zip(h,z))
assert F('.2647')<a0<a1<F('.2648')
for i in range(8):
    U=sum(h[i:])
    M=F('.309')
    assert U/z[i]<F('.840')
    v=sum(h[j]*log_bounds(U/(M*z[j]))[1] for j in range(i,8))
    assert v<U
    assert (x[i+1]-z[i])*h[i] > (lam+32*4**i*(4+2*i)*F('.0000026')*(i<7))*(x[i]+F(13,D))/(32*a*4**i)
    assert (x[i+1]-z[i])*D>20
    print(i+1, 'profile, integral and layer checks: PASS')
assert F('.99997')+a0-F('.309')>a
tail=lam/(4*a*4**8*x[-1])*(2+F(13+2*9,338))
lam0=F('.956')
assert (lam/16-lam0/15)**2*K>(4*4**8*x[-1]**2*al**3)**2
assert al**2<K*F('.0000026')**2
T=[1,1,1,1]
for n in range(4,16):
    T.append(T[n-3]+T[n-4])
    assert T[n-3]>=T[n-4]
assert T[-1]==15
balls=1/lam0+F(5,2)+F(4,3)*sum(x[1:7])+F(3,2)*(x[7]+2*x[8])+16*x[7]+F(2*(13*8+2*9)+16*13,D)
assert tail<F('.00254')
assert 1+F('.2648')+F('.00254')<B
assert balls<C
print('average:',float(a0),float(a1))
print('tail:',float(tail),'balls:',float(balls))
print('coefficient:',float(B/F('.51099')+C*al+F(1,197000)))
print('all rational bounds PASS')

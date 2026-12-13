"""Exact rational checks for threshold-harmonic-524.md. No tree enumeration."""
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
D,K=100000,50_000_000_000
al,lam,a=vec('.475 .888 .954')
z=vec('.285 .0687 .0177 .00458 .0012 .000345 .000345 .000345')
x=vec('1 .5575 .2302 .0832 .02772 .00886 .00297 .00284 .00284')
h=vec('.10675902 .02510894 .00639299 .00163672 .00041312 .00009729 .00000883 .00000212')
B,C=vec('1.2422 5.5066')
assert al**2*K>(D+1)**2
assert (al-F('.47499'))**2*K>1
assert B/F('.47499')+C*al+F(1,220000)<F('5.231')<F('5.24')
assert F('5.24')**2<K*F('.00003')**2
assert 4*B*C*K>10**12
assert F('5.24')**2<200_000_000_000*F('.00001172')**2
assert log_bounds(1/z[-1])[1]<9
assert D*z[-1]>=27
assert D*x[-1]==284
assert F(10,512)*x[-1]<F(9,D) and F(10,512)<F(9,284)
assert all(z[i]>=z[i+1] for i in range(7))
a0=sum(H*log_bounds(1/Z)[0]-2*H/(D*Z) for H,Z in zip(h,z))
a1=sum(H*log_bounds(1/Z)[1] for H,Z in zip(h,z))
assert F('.23945')<a0<a1<F('.23951')
for i in range(8):
    U=sum(h[i:])
    M=F('.285')
    assert U/z[i]<F('.493')
    v=sum(h[j]*log_bounds(U/(M*z[j]))[1] for j in range(i,8))
    assert v<U
    assert (x[i+1]-z[i])*h[i] > lam*(x[i]+F(13,D))/(32*a*4**i)
    assert (x[i+1]-z[i])*D>20
    print(i+1, 'profile, integral and layer checks: PASS')
assert F('.99997')+a0-F('.285')>a
tail=lam/(4*a*4**8*x[-1])*(2+F(13+2*9,284))
lam0=F('.8879')
assert (lam-lam0)**2*K>(32*4**8*x[-1]**2*al**3)**2
balls=1/lam0+F(3,4)*(4+2*(sum(x[1:])+x[-1])+F(2*(13*8+2*9),D))
assert tail<F('.00264')
assert 1+F('.23951')+F('.00264')<B
assert balls<C
print('average:',float(a0),float(a1))
print('tail:',float(tail),'balls:',float(balls))
print('coefficient:',float(B/F('.47499')+C*al+F(1,220000)))
print('all rational bounds PASS')

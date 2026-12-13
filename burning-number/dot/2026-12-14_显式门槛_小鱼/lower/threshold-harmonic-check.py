"""Exact rational checks for threshold-harmonic.md. No tree enumeration."""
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
z=vec('.199 .0623 .0218 .008 .00304 .00118 .000464 .000185')
h=vec('.0987 .01994 .00455 .001075 .000260 .0000633 .0000156 .0000039')
D,K=242000,340_000_000_000
al,th,lam,a=vec('.421 .44 .7 .92')
B,C=vec('1.244 7.002')
assert al**2*K>(D+1)**2
assert (al-F('.42099'))**2*K>1
assert B/F('.42099')+C*al+F(1,580000)<F('5.903')
assert F('5.903')**2<K*F('.0000102')**2
assert log_bounds(1/z[-1])[1]<9
assert D*z[-1]>44
assert D*th**8>339 and D*th**8<340
assert F(10,512)*th**8<F(9,D) and F(10,512)<F(9,339)
assert all(z[i]>z[i+1] for i in range(7))
a0=sum(H*log_bounds(1/Z)[0]-2*H/(D*Z) for H,Z in zip(h,z))
a1=sum(H*log_bounds(1/Z)[1] for H,Z in zip(h,z))
assert F('.23936')<a0<a1<F('.23939')
for i in range(8):
    U=sum(h[i:])
    M=F('.314')
    assert U/z[i]<F('.627')
    # max_x sum H ln(x/z) - M x occurs at x=U/M
    v=sum(h[j]*log_bounds(U/(M*z[j]))[1] for j in range(i,8))
    assert v<U
    assert (th**(i+1)-z[i])*h[i] > lam*(th**i+F(13,D))/(32*a*4**i)
    assert (th**(i+1)-z[i])*D>20
    print(i+1, 'profile, integral and layer checks: PASS')
assert F('.9999898')+a0-F('.314')>a
tail=lam/(4*a*(4*th)**8)*(2+F(13+2*9,339))
assert tail<F('.00433')
assert 1+a1+tail<B
balls=1/lam+4+2*(sum(th**i for i in range(1,9))+th**8)+F(2*(13*8+2*9),D)
assert balls<C
print('average:',float(a0),float(a1))
print('tail:',float(tail),'balls:',float(balls))
print('coefficient:',float(B/F('.42099')+C*al+F(1,580000)))
print('all rational bounds PASS')

# Section 7: rescale the same table.
r=F('.995')
aa=F('.925')
bb,cc=vec('1.2426 7.0017')
assert F('.23817')<r*a0<r*a1<F('.23820')
assert r*F('.314')<F('.3125')
assert F('.9999898')+F('.23817')-F('.3125')>aa
assert aa*r>a
assert tail*a/aa<F('.00431') and balls<cc
assert 1+F('.23820')+F('.00431')<bb
assert bb/F('.42099')+cc*al+F(1,580000)<F('5.89934')<F('5.90')
assert F('5.90')**2<460_000_000_001*F('.00000870')**2
assert F('5.90')**2<350_000_000_001*F('.00001')**2
print('rescaled coefficient:',float(bb/F('.42099')+cc*al+F(1,580000)))
print('rescaled rational bounds PASS')

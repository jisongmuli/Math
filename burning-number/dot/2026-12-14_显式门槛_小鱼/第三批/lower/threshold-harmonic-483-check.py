"""Exact rational checks for threshold-harmonic-483.md. No tree enumeration."""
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
D,K=80000,27_000_000_000
al,lam,a=vec('.49 .4515 .9185')
z=vec('.19483 .056365 .019406 .008217 .0041265 .0019699 .00042854 .00042854')
x=vec('1 .4464 .18165 .07072 .027 .01025 .00392 .00138 .00354')
h=vec('.061162648 .015748636 .004570345 .001512308 .000671400 .000452646 .000302136 .000001040')
B,C=vec('1.182 4.9211')
assert al**2*K>(D+1)**2
assert (al-F('.48999'))**2*K>1
assert B/F('.48999')+C*al+F(1,164000)<F('4.824')<F('4.83')
assert F('4.83')**2<K*F('.00003')**2
assert 4*B*C*K>790000**2
assert F('4.824')**2<27_700_000_001*F('.00002899')**2
assert log_bounds(1/z[-1])[1]<9
assert D*z[-1]>=24
assert D*x[-1]>283
assert F(10,512)*x[-1]<F(9,D) and F(10,512)<F(9,283)
assert all(z[i]>=z[i+1] for i in range(7))
a0=sum(H*log_bounds(1/Z)[0]-2*H/(D*Z) for H,Z in zip(h,z))
a1=sum(H*log_bounds(1/Z)[1] for H,Z in zip(h,z))
assert F('.17941')<a0<a1<F('.17947')
G=lambda i:F(7,2)**min(i,6)*4**max(i-6,0)
for i in range(8):
    U=sum(h[i:])
    M=F('.2605')
    assert U/z[i]<F('.708')
    v=sum(h[j]*log_bounds(U/(M*z[j]))[1] for j in range(i,8))
    assert v<U
    assert (x[i+1]-z[i])*h[i] > (lam+32*G(i)*(7+2*i)*F('.000003')*(i<7))*(x[i]+F(13,D))/(32*a*G(i))
    assert (x[i+1]-z[i])*D>20
    print(i+1, 'profile, integral and layer checks: PASS')
assert F('.99997')+a0-F('.2605')>a
tail=lam/(4*a*G(8)*x[-1])*(2+F(13+2*9,283))
lam0=F('1.311')
assert (lam/16-lam0/F('46.5'))**2*K>(7*G(8)*x[-1]**2*al**3)**2
assert al**2<K*F('.000003')**2
def up(x): return -(-x.numerator//x.denominator)
g={i:i+up(F(240*(120-2*i),3*(120-i))) for i in range(40,61)}
assert all(g[i]>=g[i+1] for i in range(40,60))
table=[[F(1)]*391]
for h0 in range(1,8):
    L=lambda j:table[-1][j] if j>=0 else F(0)
    nxt=[max(F(1),F(3,2)*L(j-60),2*L(j-80),min(L(j-i-1)+L(j-g[i]) for i in range(40,60))) for j in range(391)]
    assert all(x0<=x1 for x0,x1 in zip(nxt,nxt[1:]))
    table.append(nxt)
assert table[7][390]==F('46.5') and table[2][140]==F('3.5')
balls=1/lam0+F(13,4)+F(7,6)*sum(x[1:7])+F(3,2)*(x[7]+2*x[8])+19*x[7]+F(2*(13*8+2*9)+19*13,D)
assert tail<F('.00249')
assert 1+F('.17947')+F('.00249')<B
assert balls<C
print('average:',float(a0),float(a1))
print('tail:',float(tail),'balls:',float(balls))
print('coefficient:',float(B/F('.48999')+C*al+F(1,164000)))
print('all rational bounds PASS')

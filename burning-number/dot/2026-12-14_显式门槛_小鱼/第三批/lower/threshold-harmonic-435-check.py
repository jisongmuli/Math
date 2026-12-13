"""Exact rational checks for threshold-harmonic-435.md. No tree enumeration."""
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
D,K=40000,11_000_000_000
al,lam,a=vec('.403 .3024 .694')
z=vec('.1322 .0809 .02577 .01162 .00612 .00273 .000882 .000577')
x=vec('1 .442 .212 .0898 .0376 .01655 .00765 .00347 .0043')
beta=F('.694')
G=lambda i:F(7,2)**min(i,6)*4**max(i-6,0)
lam0=F('1.075')
h=vec('.0440978030 .0133013416 .0038962265 .0013616550 .0006443101 .0004249920 .0003602856 .0000018886')
B,C=vec('.8761 5.3832')
Zlo,Zhi=vec('.87396 .87411')
assert al**2*K>(D+1)**2 and (al-F('.40299'))**2*K>1
assert B/F('.40299')+al*C+F(1,104000)<F('4.344')
assert F('4.344')**2<K*F('.00005')**2
assert 4*B*C*K>450000**2
assert F('4.344')**2<22_500_000_001*F('.00002899')**2
assert F('4.344')**2<15_500_000_001*F('.00003499')**2
assert al**2<K*F('.000004')**2
assert log_bounds(F(2))[1]<beta and log_bounds(F(2))[0]>F(1,2)
assert log_bounds(1/z[-1])[1]<9
assert D*x[-1]>=172 and F(9,256)<F(8,172) and F(9,256)*x[-1]<F(8,D)
assert z[0]>x[-1]/2+F(2,D)
assert all(z[i]>=z[i+1] for i in range(7))
for i in range(8):
 assert sum(h[i:])/z[i]<F('.485')
 assert h[i]*(x[i+1]-z[i])>(lam+32*G(i)*(7+2*i)*F('.000004')*(i<7))*(x[i]+F(13,D))/(32*a*G(i))
 assert (x[i+1]-z[i])*D>20
U=sum(h)
L0=sum(h[j]*log_bounds(z[0]/z[j])[0] for j in range(1,8))
L1=sum(h[j]*log_bounds(z[0]/z[j])[1] for j in range(1,8))
def density(x):return x+(1-x)/beta
zm=F('.99995')
den=1/z[0]
zl=(zm+L0-2*sum(H/Z for H,Z in zip(h[1:],z[1:]))/D+U/beta*(log_bounds(den)[0]-2*den/D))/density(z[0])
zu=(1+L1+2*sum(h[1:])*den/D+U/beta*(log_bounds(den)[1]+den/D))/density(z[0]+F(2,D))
print('L0,L1',float(L0),float(L1),'Z',float(zl),float(zu))
print('Pmax',max(float(sum(h[i:])/z[i]) for i in range(8)))
assert Zlo<zl<=zu<Zhi
pm=Zlo-a
print('low residual',float(pm))
for i in range(1,8):
 W=sum(h[i:])
 low=W-sum(h[j]*log_bounds(W/(pm*z[j]))[1] for j in range(i,8))
 print(i,'low:',float(low),float(low/W))
 assert low>0
zstar=U/(Zlo-beta*a)
high=(Zlo-a)*z[0]-L1-(2*sum(h[1:])+U/beta)*den/D-2*(1/beta-1)*Zhi/D+(Zlo/beta-a)*(zstar-z[0])-U/beta*log_bounds(zstar/z[0])[1]
assert high>F('.00015')
print('high:',float(high),float(zstar))
tail=lam/(4*a*G(8)*x[-1])*(2+F(13+2*8,172))
balls=1/lam0+F(41,12)+F(7,6)*sum(x[1:7])+F(3,2)*(x[7]+2*x[8])+19*x[7]+F(2*(13*8+2*8)+19*13+7,D)
print('tail,cut',float(tail),float(balls),'B,C',float(zu+tail),float(balls))
print('coef',float(B/F('.40299')+C*al+F(1,104000)))
print('volume',float((lam/16-lam0/F('57'))**2*K),float((7*G(8)*x[-1]**2*al**3)**2))
assert tail<F('.00187') and Zhi+F('.00187')<B
assert balls<C
assert (lam/16-lam0/F('57'))**2*K>(7*G(8)*x[-1]**2*al**3)**2
def up(x): return -(-x.numerator//x.denominator)
g={i:i+up(F(240*(120-2*i),3*(120-i))) for i in range(40,61)}
assert all(g[i]>=g[i+1] for i in range(40,60))
table=[[F(1)]*411]
for h0 in range(1,8):
 L=lambda j:table[-1][j] if j>=0 else F(0)
 nxt=[max(F(1),F(3,2)*L(j-60),2*L(j-80),min(L(j-i-1)+L(j-g[i]) for i in range(40,60))) for j in range(411)]
 assert all(x0<=x1 for x0,x1 in zip(nxt,nxt[1:]))
 table.append(nxt)
assert table[7][410]==57 and table[2][140]==F('3.5')
print('all rational tests PASS')

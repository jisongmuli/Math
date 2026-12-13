"""Exact rational checks for threshold-harmonic-416.md. No tree enumeration."""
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
D,K=23000,4_200_000_000
al,lam,a=vec('.416 .411 .849')
z=vec('.16845 .04727 .014045 .004408 .00204 .00193 .00186 .00186')
x=vec('1 .4475 .1804 .06844 .02515 .00943 .00432 .00279 .00338')
beta=F('.694')
G=lambda i:F(7,2)**min(i,4)*4**max(i-4,0)
lam0=F('1.193')
W=F('.0000065')
g=lambda i: lam+96*G(min(4,i))*W
h=vec('.0543305553 .0146274084 .0041869327 .0012518344 .0004321791 .0001305420 .0000413623 .0000043808')
B,C=vec('.8672 4.977')
Zlo,Zhi=vec('.8641 .8644')
assert al**2*K>(D+1)**2 and (al-F('.41598'))**2*K>1
assert B/F('.41598')+al*C+F(1,64000)<F('4.156')
assert F('4.156')**2<K*F('.00007')**2
assert 4*B*C*K>260000**2
assert F('4.156')**2<14_200_000_001*F('.00003499')**2
assert F('4.156')**2<10_900_000_001*F('.00003999')**2
assert F('4.156')**2<7_000_000_001*F('.00004999')**2
assert al**2<K*W**2
assert log_bounds(F(2))[1]<beta and log_bounds(F(2))[0]>F(1,2)
assert log_bounds(1/z[-1])[1]<9
assert D*x[-1]>=77 and F(8,128)<F(7,77) and F(8,128)*x[-1]<F(7,D)
assert z[-1]>x[-1]/2
assert all(z[i]>=z[i+1] for i in range(7))
for i in range(8):
 assert sum(h[i:])/z[i]<F('.446')
 assert h[i]*(x[i+1]-z[i])>g(i)*(x[i]+F(15,D))/(32*a*G(i))
 assert (x[i+1]-z[i])*D>20
kl=z[-1]; ku=z[-1]+F(3,D)
U=sum(h)
S0=sum(H*(log_bounds(1/Z)[0]-2/(D*Z)-F(1,D-1)) for H,Z in zip(h,z))
S1=sum(H*log_bounds(1/Z)[1] for H,Z in zip(h,z))
zl=(beta*F('.99993')+S0)/(1-(1-beta)*kl)
zu=(beta+S1)/(1-(1-beta)*ku)
print('S0,S1',float(S0),float(S1),'Z',float(zl),float(zu))
print('Pmax',max(float(sum(h[i:])/z[i]) for i in range(8)))
assert Zlo<zl<=zu<Zhi
for i in range(8):
 U=sum(h[i:])
 for d0,d1,s,c in [(kl,ku,beta*(Zlo-a),0),(ku,1,Zlo-beta*a,(1-beta)*Zlo*ku)]:
  q=min(max(U/s,d0),d1)
  margin=s*q-c-sum(h[j]*log_bounds(q/z[j])[1] for j in range(i,8))
  assert margin>F('.000013')
  print(i,'min:',float(q),float(margin))
tail=g(4)/(4*a*G(8)*x[-1])*(2+F(15+2*7,77))
balls=1/lam0+F(13,4)+F(7,6)*sum(x[1:5])+F(3,2)*(sum(x[5:])+x[8])+F(2*(15*8+2*7)+7,D)
print('tail,cut',float(tail),float(balls),'B,C',float(zu+tail),float(balls))
print('coef',float(B/F('.41598')+C*al+F(1,64000)))
print('volume',float((lam/16-lam0/F('46.5'))**2*K),float((7*G(8)*x[-1]**2*al**3)**2))
assert tail<F('.00272') and Zhi+F('.00272')<B
assert balls<C
assert (lam/16-lam0/F('46.5'))**2*K>(7*G(8)*x[-1]**2*al**3)**2
def up(x): return -(-x.numerator//x.denominator)
g={i:i+up(F(240*(120-2*i),3*(120-i))) for i in range(40,61)}
assert all(g[i]>=g[i+1] for i in range(40,60))
table=[[F(1)]*411]
for h0 in range(1,8):
 L=lambda j:table[-1][j] if j>=0 else F(0)
 nxt=[max(F(1),F(3,2)*L(j-60),2*L(j-80),min(L(j-i-1)+L(j-g[i]) for i in range(40,60))) for j in range(411)]
 assert all(x0<=x1 for x0,x1 in zip(nxt,nxt[1:]))
 table.append(nxt)
assert table[7][390]==F('46.5') and table[2][140]==F('3.5')
print('all rational tests PASS')

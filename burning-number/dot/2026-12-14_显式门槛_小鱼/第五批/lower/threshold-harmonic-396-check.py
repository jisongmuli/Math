"""Exact rational checks for threshold-harmonic-396.md. No tree enumeration."""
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
D,K=22000,3_000_000_000
al,lam=vec('.415 .4885')
z=vec('.18306 .05872 .01984 .00695 .00262 .001944 .001944 .001944')
x=vec('1 .43484 .18159 .07312 .02868 .01116 .004885 .003026 .003587')
beta=F('.6932')
G=lambda i:F(7,2)**min(i,4)*4**max(i-4,0)
tau=F('.0305')
W=F('.0000076')
g=lambda i: lam+96*G(min(4,i))*W
h=vec('.06076000485 .01553923408 .00434009808 .00128589821 .00042748502 .00012487113 .00003971629 .00000433733')
B,C,c=vec('.8246 4.7435 1.185')
a=beta*c
assert al**2*K>(D+1)**2 and (al-F('.41498'))**2*K>1
assert B/F('.41498')+al*C+F(1,54000)<F('3.956')
assert F('3.956')**2<K*F('.00008')**2
assert 4*B*C*K>210000**2
assert F('3.956')**2<10_000_000_000*F('.00003999')**2
assert F('3.956')**2<6_400_000_000*F('.00004999')**2
assert al**2<K*W**2
assert log_bounds(F(2))[1]<beta and log_bounds(F(2))[0]>F(1,2)
assert log_bounds(1/F('.0014'))[1]<7
assert D*x[-1]>=78 and F(8,128)<F(7,78) and F(8,128)*x[-1]<F(7,D)
assert z[-1]>x[-1]/2+F(1,D)
assert all(z[i]>=z[i+1] for i in range(7))
assert c*(z[0]+F(2,D))<F('.99992')
for i in range(8):
 assert h[i]*(x[i+1]-z[i])>g(i)*(x[i]+F(14,D))/(32*G(i))
 assert (x[i+1]-z[i])*D>15
def euler(C,m=256):
 a=beta*C
 y=a*z[-1]-3*C/D
 mini=y
 maxr=0
 for i in reversed(range(8)):
  if z[i]==(z[i-1] if i else 1):continue
  U=sum(h[i:])
  step=((z[i-1] if i else 1)-z[i])/m
  maxr=max(maxr,U/y)
  for _ in range(m):
   t=y+step*(C-U/y)
   q=F((t*10**12).__floor__(),10**12)
   assert y<q<=y+step*C
   y=q
 return y,mini,maxr
T0=7
balls=F(362,120)+(F(1,51)+F(3,505))/tau+F(7,6)*sum(x[1:5])+F(3,2)*(sum(x[5:])+x[8])+F(2*(14*8+2*T0)+7,D)
y,mini,maxr=euler(c)
assert y>F('1.00031') and mini>F('.0014') and maxr<F('.457')
tail=g(4)/(4*a*G(8)*x[-1])*(2+F(14+2*T0,78))
assert tail<F('.00312') and a+F('.00312')<B
assert balls<C
assert (lam/16-tau)**2*K>(7*G(8)*x[-1]**2*al**3)**2
print('tau',float(tau))
print('Euler',float(y),float(mini),float(maxr))
print('tail, cut, coefficient',float(tail),float(balls),float(B/F('.41498')+al*C+F(1,54000)))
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
assert [2*z for z in table[7][362:399]]==[65,66,67,68,68,69,70,71,72,72,74,75,76,77,78,79,80,81,82,83,84,85,86,87,88,89,91,92,93,94,95,96,97,98,99,101,102]
assert max(F(j,120)/table[7][361+j] for j in range(1,37))==F(3,505)
for i in range(40,60):
 t=F(g[i],120)
 e=F(i,120)
 delta=t-e
 A=2*e-F(3,10)
 assert e+t>=1 and t>=F(62,120)
 assert 4*t-F(9,10)>1
 assert 3*t-F(3,5)>=F(19,20)
 assert e+2*t-F(3,5)>=F(9,10)
 assert 2*e+t-F(3,5)>=F(11,15)
 if i<=53: assert 2*t-F(3,10)>=F(140,120)-F(3,10)>F(6,7)
 if i>=58: assert A>=F(2,3)
 if i>=54 and i<=57:
  L=lambda x:1-x-delta*(11-21*x)/4
  assert 0<=delta<=F(1,8) and (A-L(2*A-1))*4800==[60,73,60,136][i-54]
  for x in [0,F(1,7),F(1,3),1]:
   assert L(x)+2*delta>=min(1-x,F(6,7))
   assert L(x)+delta>=min(1-x,F(2,3))
assert F(362,120)+(F(1,51)+F(3,505))/tau<F('3.854321')
for k0,e0 in [(6270000000,'.00004999'),(5180000000,'.00005499'),(4350000000,'.00005999'),(3710000000,'.00006499'),(3200000000,'.00006999')]:
 assert F('3.956')**2<k0*F(e0)**2
print('all rational tests PASS')

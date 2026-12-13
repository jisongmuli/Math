"""Exact rational checks for threshold-harmonic-3789.md. No tree enumeration."""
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
D,K=14100,1_000_000_000
al,am,W=vec('.447 .446968 .00001414')
z=vec('.219 .07735 .02688 .00827 .00256 .00190 .00190 .00190')
h=vec('.07833 .02216 .00684 .002496 .0003954 .0001067 .00003381 .00001898')
B,C,c,beta=vec('.8529 4.207 1.2265 .6932')
a=beta*c
assert al**2*K>(D+1)**2 and (al-am)**2*K>1 and al**2<K*W**2
assert log_bounds(F(2))[1]<beta and log_bounds(F(2))[0]>F(1,2)
assert log_bounds(F(1000))[1]<7
assert c*(z[0]+F(2,D))<F('.99988')
assert all(z[i]>=z[i+1] for i in range(7))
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

y,mini,maxr=euler(c)
print('Euler',float(y),float(mini),float(maxr))
assert y>1 and mini>F('.001') and maxr<F('.52')
def up(x): return -(-x.numerator//x.denominator)
g={i:i+up(F(240*(120-2*i),3*(120-i))) for i in range(40,61)}
assert all(g[i]>=g[i+1] for i in range(40,60))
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

n=[343,175,178,195,251,180,180,180,180]
T=[F(q,120) for q in n]
W0,goal,sm=vec('.000085 .000137 .0036')
w=[W0]*4+[(W0+goal)/4**i+F(1,10**12) for i in range(5)]
assert 6*W+3*W/K<W0 and 4*(3*W/K)<F(1,10**12)
rho=[F(0)]*9
for i in range(7,-1,-1):rho[i]=(T[i+1]+rho[i+1]*w[i+1])/(2*h[i])
print('rates',*[float(v) for v in rho])
def grid(S,cap):
 prev=S[:cap+1]
 for step in range(10):
  P=lambda j:prev[j] if j>=0 else F(0)
  cur=[max(S[j],F(3,2)*P(j-60),2*P(j-80),min(P(j-i-1)+P(j-g[i]) for i in range(40,60))) for j in range(cap+1)]
  assert all(u<=v for u,v in zip(cur,cur[1:]))
  prev=cur
 return prev
cap=n[0]+36
S=[[F(0)]*(cap+1) for i in range(9)]
S[4]=[goal]*(cap+1)
for i in range(3,-1,-1):
 f=grid(S[i+1],n[i+1]+36)
 for u in range(cap+1):
  raw=max(min(f[n[i+1]+j],(u-j)/(120*rho[i])) for j in range(min(36,u)+1))
  S[i][u]=F((raw*10**12).__floor__(),10**12)
 assert S[i][0]==0 and S[i][1]>0
 print(i,'Smax',float(S[i][-1]))
P=grid(S[0],cap)
omega=max(F(j,120)/P[n[0]+j-1] for j in range(1,37))
head=T[0]+1/P[cap]+omega
print('F,omega,head',P[cap],omega,float(head))
r=R=1+F(2,D)
fee=(1/P[cap]+omega)+r*T[0]
simple=fee+r*w[0]*rho[0]
for i in range(1,9):
 base=z[i-1]+F(14,D)
 r=base+w[i-1]*r/(2*h[i-1])
 R=base+(w[i-1]+(S[i-1][-1] if i<=4 else 0))*R/(2*h[i-1])
 fee+=r*T[i];simple+=base*(T[i]+rho[i]*w[i])
 print('rank',i,float(r),float(R))
assert fee==simple
assert R<sm
assert sm*D>50 and sm/2+1/F(D)<z[-1] and F(7,64)*sm<7/F(D)
assert (3*sm**2*al**3)**2/K<F(4,10**20)
v8=w[8]+F(2,10**10)
tail=4*v8/(a*sm)*(2+F(2*7,50))
balls=fee+F(3,2)*sm+F(21,D)
print('tail',float(tail),'B',float(a+tail),'C',float(balls))
print('coefficient',float(B/am+al*C+F(1,31000)))


assert P[379]==F('1.610325770448') and omega==F(75000000000,398501705627)
assert [S[j][-1] for j in range(4)]==list(vec('.068569896996 .020348761828 .006129666218 .0019865'))
assert y==F('1.000138624887')
assert tail<F('.002584520') and a+F('.002585')<B
assert balls<F('4.206573')<C
assert B/am+al*C+F(1,31000)<F('3.789') and 4*B*C*K>119000**2
assert F('3.789')**2<F('.00012')**2*K
for k0,e0 in [(1780000000,'.00008999'),(1440000000,'.00009999'),(1190000000,'.00010999')]:
    assert F('3.789')**2<k0*F(e0)**2
print('All exact checks pass.')

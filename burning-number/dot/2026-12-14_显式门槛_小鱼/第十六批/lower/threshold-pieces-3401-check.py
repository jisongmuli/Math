"""Exact rational checks for threshold-pieces-3401.md. No tree enumeration."""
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
D,K=5460,129_000_000
al,am,W=vec('.484 .483911 .00004262')
z=vec('.219 .07735 .02688 .00827 .00256 .00242 .00242 .00242')
h=vec('.07833 .02216 .00684 .002496 .0003954 .0001067 .00003381 .00001898')
B,C,c,beta,b=vec('.981 3.435 1.4118 .6932 .28')
a=beta*c-b*c*(z[-1]+F(2,D))
assert al**2*K>(D+1)**2 and (al-am)**2*K>1 and al**2<K*W**2
assert log_bounds(F(2))[1]<beta and log_bounds(F(2))[0]>F(1,2)
assert log_bounds(F(1000))[1]<7
assert c*(z[0]+F(2,D))<F('.99964')
assert all(z[i]>=z[i+1] for i in range(7))
def euler(C,b=F(0),m=4096):
 a=beta*C-b*C*(z[-1]+F(2,D))
 y=a*z[-1]-3*C/D
 mini=y
 maxr=0
 for i in reversed(range(8)):
  if z[i]==(z[i-1] if i else 1):continue
  U=sum(h[i:])
  step=((z[i-1] if i else 1)-z[i])/m
  maxr=max(maxr,U/y)
  for _ in range(m):
   t=y+step*(C-U/y-b/beta*(y+C*step+3*C/D))
   q=F((t*10**12).__floor__(),10**12)
   assert y<q<=y+step*C
   y=q
 return y,mini,maxr

y,mini,maxr=euler(c,b)
print('Euler',float(y),float(mini),float(maxr),'gamma',float(c),'a',float(a))

assert c*beta==F('.97865976') and a>F('.97755')
assert y>1 and mini>F('.001') and maxr<F('.52') and 2*a>c
assert c-b/beta*c*(1+F(1,D))-F('.52')>F('.30')
assert F('1.000026')**2*(1-b/D)>1
assert F('1.000026')*(B/am+al*C+F(1,11357))<F('.00036')*11357

def up(x):return -(-x.numerator//x.denominator)
A0,J0=vec('1.09 .014')
assert 1/(2+beta)>F('.37')
for r in range(1,12):
    w=max(F('.95'),A0-(r-1)*J0)
    lo=F(0)
    for m in range(1,60):
        x=lo+F(1,2**m)
        if x**r*(A0+w)<=A0: lo=x
    chk=r*A0*(1-lo)*(F('.74')+F('.52')/(1+lo))
    print('fragment',r,float(chk))
    assert chk<beta
assert A0*log_bounds(1+F('.95')/A0)[1]<beta

q=8
M=120*q; A=M//3; H=M//2; U=2*A; J=36*q
g={i:i+up(F(2*M*(M-2*i),3*(M-i))) for i in range(A,H+1)}
assert all(g[i]>=g[i+1] for i in range(A,H))
res=[]
for i in range(A,H):
 t=F(g[i],M)
 e=F(i,M)
 delta=t-e
 X=2*e-F(3,10)
 assert e+t>=1 and t>=e+2*(1-2*e)/(3*(1-e)) and t<=F(2,3)
 if e>=F('.45'):
  assert 3*e-F('.6')>=F(3,4) and 4*e-F('.9')>=F(4,5) and 5*e-F('1.2')>=1
 else:
  assert 4*t-F(9,10)>1
  assert 3*t-F(3,5)>=F(14,15)
  assert e+2*t-F(3,5)>=F(6,7)
  assert 2*e+t-F(3,5)>=F(2,3)
 if e<=F('.44'): assert 2*t-F(3,10)>F(6,7)
 elif e>=F(29,60):assert X>=F(2,3)
 else:
  L=lambda x:1-x-delta*(11-21*x)/4
  assert 0<=delta<=F(4,21) and X-L(2*X-1)>F('.0055')
  res.append(X-L(2*X-1))
  for x in [0,F(1,7),F(1,3),1]:
   assert L(x)+2*delta>=min(1-x,F(6,7))
   assert L(x)+delta>=min(1-x,F(2,3))
assert min(res)==F(11,1920)
print('early gap',min(res),float(min(res)))

n=[2712,1400,1424,1560,2008,1440,1440,1440,1440]
T=[F(t,M) for t in n]
W0,goal,sm=vec('.000256 .000137 .0076')
w=[W0]*4+[(W0+goal)/4**i+F(2,10**12) for i in range(5)]
assert 6*W+3*W/K<W0 and 3*W/K<F(2,10**12)
w[:8]=[w[i]+2*h[i]*J0 for i in range(8)]
h=[x*A0 for x in h]
rho=[F(0)]*9
for i in range(7,-1,-1):rho[i]=(T[i+1]+rho[i+1]*w[i+1])/(2*h[i])
print('rates',*[float(v) for v in rho])
# Exact fixed denominators. F_0 uses 10^12, on each pass double the denominator,
# so 1.5-times a previous value, and all sums, are exact integers.
scale=10**12
def grid(S,cap):
 prev=S[:cap+1]
 pairs=[(i+1,g[i]) for i in range(A,H)]
 for step in range(10):
  ext=[0]*U+prev
  cur=[]
  for j in range(cap+1):
   r=j+U
   ray=min(ext[r-u]+ext[r-v] for u,v in pairs)
   cur.append(max(S[j]<<(1+step),3*ext[r-H],4*ext[r-U],2*ray))
  assert all(u<=v for u,v in zip(cur,cur[1:]))
  if all(2*a==b for a,b in zip(prev,cur)):
   return [v<<(9-step) for v in cur]
  prev=cur
 return prev
cap=n[0]+J
S=[[0]*(cap+1) for i in range(9)]
S[4]=[int(goal*scale)]*(cap+1)
for i in range(3,-1,-1):
 f=grid(S[i+1],n[i+1]+J)
 tail=[f[n[i+1]+j]>>10 for j in range(J+1)]
 lam=scale/(M*rho[i])
 inc=[r*lam.numerator//lam.denominator for r in range(cap+1)]
 for u in range(cap+1):
  S[i][u]=max(min(tail[j],inc[u-j]) for j in range(min(J,u)+1))
 assert S[i][0]==0 and S[i][1]>0
 print(i,'Smax',S[i][-1])
P=[F(v,scale*1024) for v in grid(S[0],cap)]
omega=0
head=T[0]
print('F,head',P[n[0]],float(head))
r=R=1+F(2,D)
fee=r*T[0]
simple=fee+r*w[0]*rho[0]
for i in range(1,9):
 base=z[i-1]*(1-J0/A0)+F(14,D)
 r=base+w[i-1]*r/(2*h[i-1])
 R=base+(w[i-1]+(F(S[i-1][-1],scale) if i<=4 else 0))*R/(2*h[i-1])
 fee+=r*T[i];simple+=base*(T[i]+rho[i]*w[i])
 print('rank',i,float(r),float(R))
 assert R<vec('.65 .36 .18 .089 .047 .026 .014 .0072')[i-1]
assert fee==simple and R<sm
assert sm*D>40  and F(7,64)*sm<6/F(D)
assert (3*sm**2*al**3)**2/K<F(4,10**18)
v8=w[8]+F(2,10**9)
assert (D*z[-1]+1)/(D*sm/2+2)>=F(3,5) and z[-1]>=F(3,10)*sm
a=F(21,25)*a
tail=4*v8/(a*sm)*(2+F(2*6,40))
balls=fee+F(3,2)*sm+F(18,D)
print('tail',float(tail),'B',float(c*beta+tail),'C',float(balls))
bound=F('1.000026')*((B-b/2)/am+al*C+F(2,11357))
print('effective coefficient',float(bound))



assert P[n[0]]==F(540954647613,500000000000)>F('1.0819')
assert [S[j][-1] for j in range(4)]==[70422616584,19849907996,5778996587,2055000000]
assert y==F('1.000122425896')
assert tail<F('.002267') and c*beta+F('.002267')<B
assert balls<F('3.434804')<C
assert F('.500014')*(1+1/F('1.000026'))>1
assert bound<F('3.401') and 4*(B-F('.500014')*b)*C*K>38500**2
assert 11357**2<K and F('3.401')/11357+F('.000027')/K<F('.000300')
assert F('3.401')**2<133000000*F('.000294999')**2
nrat=2*W/(F('1.0819')-330*W)+F(1,K)
assert nrat<F('.00007984')
assert nrat/(1-F(2,K))<F('.00008') and nrat*F('1.000026')<F('.00008')
assert (F('1.0819')/W-330)/2>326 and 326*F('.999974')>325
print('N/k',float(nrat),'MZ',float(F('3.401')/11357+F('.000027')/K))
print('All exact checks pass.')

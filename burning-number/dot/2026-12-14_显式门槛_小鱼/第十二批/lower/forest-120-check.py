"""Exact arithmetical check of the 120p shallow-component lemma. No tree enumeration."""
from itertools import product,combinations
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import numpy as np

D=2592000
delta=F('.12')
def chain(n,hi):
 return [(0,)*z+(hi,)*(n-z) for z in range(n+1)]

def chains(n,w,t):
 k=2 if n==6 else 1
 v=min(t,w)
 return [p+(w,)*j for j in range(k+1) for p in chain(n-j,v)]

@lru_cache(None)
def ordinary(m,span):
 v=set()
 Q=3009*36
 r=601*36
 for a,b,t,e in [(0,0,0,0),(r,0,0,0),(r,0,r,0),(0,r,0,0),(0,r,0,r)]:
  M=8646*36-2*Q+6*b-2*t+2*e
  for u,w in [(0,0),(6*a,0),(6*a,2*a+2*b),(0,2*a+2*b),(6*a,2*a+3*b),(5*a,3*a+3*b),(0,3*a+3*b)]:
   R=(D+2*Q)//3
   T=R-2*(u+w+Q)
   C=R-T
   assert 0<M<T
   if m=='N':
    yy={'A':[(0,0),(M,M)],'C':list(product((0,M),(M,T))),'D':[(M,M),(T,T)]}[span]
    for (o,p),g,h in product(yy,chains(6,w,2*(a+b)),chain(2,u)):
     x=o+(C if span =='D' else 0)
     y=p+(C if span in 'CD' else 0)
     v.add((x+2*g[0],x+R+2*g[2],o+2*R+2*g[4]+2*h[0],
            y+2*g[1],y+R+2*g[3],p+2*R+2*g[5]+2*h[1]))
   elif m=='R':
    i=int(span=='B')
    for o,p,g,h in product((M,T) if i else (0,M),(M,M+C),chains(5,w,2*(a+b)),(0,u)):
     x=o+i*C
     v.add((x+2*g[i],x+R+2*g[2+i],o+2*R+2*g[4]+2*h,
            p+2*g[1-i],p+R+2*g[3-i],0))
   else:
    assert m in 'GU'
    for o,g,h,z in product((M,T),chains(3,w,2*(a+b)),(0,u),(930*D//1000,1070*D//1000)):
     v.add((o+C+2*g[0],o+C+R+2*g[1],o+2*R+2*g[2]+2*h,0,0,z))
 return np.array(sorted(v),dtype=np.int64)

@lru_cache(None)
def prep(tag):
 x={'A':(0,120),'B':(120,200),'C':(200,2000),
    'T':(930,1070),'F':(0,0),'Y':(0,0)}[tag]
 if tag=='Y':
  c=[(0,1,19,154),(1,2,361,395),(3,4,361,395),(1,3,0,259),(2,4,0,259),
     (0,4,0,639),(0,3,19,278)]
 else:
  c=[(0,1,120,278),(1,2,361,395),(3,4,361,395),(1,3,0,34),(2,4,0,34),
     (0,4,0,639),(0,3,0,278),(1,4,361,395),(3,2,361,395)]
 E=[(i,j,w) for i,j,L,R in c for w in (L,R)]
 verts=set()
 for S in combinations(E,4):
  p={0:0}
  for _ in range(4):
   for i,j,w in S:
    if i in p and j not in p:p[j]=p[i]+w
    if j in p and i not in p:p[i]=p[j]-w
  if len(p)==5 and all(L<=p[j]-p[i]<=R for i,j,L,R in c):
   for z in x:verts.add(tuple(p[j] for j in range(1,5))+(z,0))
 assert verts
 return np.array(sorted(verts),dtype=np.int64)*(D//1000)

def row(line):
 key,span,*trial=line.split();m=key[0];l=int(key[1]); assert len(trial)==4
 L={'Y':4,'X':5,'R':4,'N':6,'F':2,'T':3,'G':4,'U':5}[m]
 isO=m in 'NRGU'
 a=ordinary(m,span) if isO else prep(span if m=="X" else m)
 vec=np.eye(7,dtype=np.int64)
 unit,v=vec[0],vec[1:]
 if m in 'NGU':
  olds=[unit+q for q in v[:3]]+[unit-q for q in v[:3]]
  news=[unit+q for q in v[3:]]
 elif m=='R':
  olds=[unit-v[3],unit+v[3],unit+v[4],unit-v[4]]
  news=[unit+q for q in v[:3]]
 else:
  olds=[unit-v[0],unit+v[0],unit+v[1],unit-v[1]]
  news=[unit-v[2],unit+v[2],unit+v[3]]
 sigma=olds[2]-olds[l]
 olds.pop(l)
 cuts=[];ix=[]
 for t in trial:
  z=list(map(int,t))
  if m in 'FTGU':
   w=olds+([v[4]] if m=='T' else [v[5]] if m=='U' else [])
  else:
   j,*z=z;assert 0<=j<3
   if (m=='N' and span in 'CD') or (m=='R' and span=='B'):assert j>0
   w=[news[j]]+olds+([v[4]] if m=='X' else [])
  assert sorted(z)==list(range(len(w)))
  ix.extend([z.index(4) if m=="X" else -1]*L)
  cuts.extend(np.cumsum([w[j] for j in z],axis=0)[:L])
 def minimum(forms):
  f=np.asarray(forms,dtype=np.int64)
  out=f[:,0]*D+np.min(a@f[:,1:].T,axis=0)
  if isO:out-=np.abs(f[:,1:4 if m in 'GU' else 7]).sum(axis=1)*36
  return out
 first=F(int(min(minimum([w-sigma for w in cuts[::L]]))),D)
 diff=minimum([w-z for w in cuts for z in cuts]).reshape((4*L,4*L))
 def gap(i,j):
  return F(int(diff[i,j]),D)/min((i%L)+1,L-j%L)
 g=[[max(gap(i,j),gap(j,i)) for j in range(4*L)] for i in range(4*L)]
 val=min(max(g[i][j],g[i][k],g[j][k]) for i,j,k in combinations(range(4*L),3))
 assert first>=2*delta and val>=delta,(line,first,val)
 print(m,l,span,first,val)
 return first,val,4*L*(4*L-1)*(4*L-2)//6
lines=Path(__file__).with_name('forest-120.md').read_text().split(chr(96)*3)[1].strip().splitlines()
data=[row(s) for s in lines]
print(min(x for x,y,n in data),min(y for x,y,n in data),sum(n for x,y,n in data))
for m in 'YXR NFTGU'.replace(' ',''):
 S=[a for a,s in zip(data,lines) if s[0]==m]
 print(m,len(S),min(x for x,y,n in S),min(y for x,y,n in S),sum(n for x,y,n in S))
assert len(lines)==36 and sum(n for x,y,n in data)==35720
assert min(x for x,y,n in data)==F(5861,24000) and min(y for x,y,n in data)==F(3,25)
p=F(1,120);j=F(1,10**6);h=F('.06')
assert 2*h<=delta and F('.199')/F('.4005')<F('.497')
assert 6*F('1.828')>=F('10.968')
assert all(F(x)-n*p-4*j>F('.5995')*h for x,n in [('.086',6),('.065',3)])
assert F('3.034')-F('1.508')+2*h<=F('1.646')
assert F('.825')+3*p<F('.913')
assert F('.40')>43*p+F(3,2)*j and F('.309')>37*p+2*j and F('.337')>39*p+2*j
assert F('1.20')-F('.172')>4*h
assert F('.148')-j>2*h and F('.199')*31>=6
assert (1-24*p)/10>9*p+j
assert max(F('104.1')*p,(39+25)*p)+10*j<1
assert max(14*p+19*j,6*p+F('.07167')+2*j)<F('.1219')
assert F('.0205')>2*p+2*j and F('.07')>8*p+5*j
assert 2*(F('.118')-8*p-9*j)-3*j>12*p+5*j
Q=F(3009,72000); Z=F(8646,72000); r=F(601,72000)
assert p+3*j<r
assert F('.5')-24*p-30*j>6*(4*p/3+Q/3+j)+3*p
assert 5*p+3*j<Q and 1-4*p-10*j>F('.8781')
R=(1+2*Q)/3+j
assert R-3*j>F('.361')+2*j
assert F(1,3)-16*r-4*Q/3-4*j>F('.143')
assert F('.019')<Z-2*Q-2*r and Z-2*Q+8*r<F('.104')
assert F(1,6)-12*r-2*Q/3-(Z-2*Q)-2*j>F('.002')
assert 2*R+4*p+2*j<F('.756')
assert Z+4*p+4*j<F('.154') and Z-8*j>F('.120')
assert max(9*p+15*j,9*p+6*j,8*p+F(1,3)*F('.5995')*h+8*j)<F('.0787')
assert Z+F('.1574')+8*j<F('.278') and Z+F('.1574')+R+8*j<F('.639')
assert R+4*p+2*j<F('.395')
assert 2*Q+20*r+4*j<F('.259') and 4*p+2*j<F('.034')
assert 13*j<F(1,72000)
assert h-j>F('.05999')>6*p+6*j
print('All rational checks passed.')


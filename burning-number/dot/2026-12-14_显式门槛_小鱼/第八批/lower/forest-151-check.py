"""Exact arithmetical check of the 151p shallow-component lemma. No tree enumeration."""
from itertools import product,combinations
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import numpy as np

D=2592000
delta=F(3,25)
def chain(n,hi):
 return [(0,)*z+(hi,)*(n-z) for z in range(n+1)]

@lru_cache(None)
def ordinary(m,span):
 v=set()
 Q=2892*36
 r=477*36
 for a,b in [(0,0),(r,0),(0,r)]:
  M=8646*36-2*Q+6*b
  for u,w in [(0,0),(8*a,0),(8*a,2*a+3*b),(7*a,3*a+3*b),(0,3*a+3*b)]:
   R=(D+2*Q)//3
   T=R-2*(u+w+Q)
   C=R-T
   assert 0<M<T
   if m=='N':
    yy={'A':[(0,0),(M//2,M//2)],'B':[(M//2,M//2),(M,M)],
        'C':list(product((0,M),(M,T))),'D':[(M,M),(T,T)]}[span]
    for (o,p),g,h in product(yy,chain(6,w),chain(2,u)):
     x=o+(C if span=='D' else 0)
     y=p+(C if span in 'CD' else 0)
     v.add((x+2*g[0],x+R+2*g[2],o+2*R+2*g[4]+2*h[0],
            y+2*g[1],y+R+2*g[3],p+2*R+2*g[5]+2*h[1]))
   elif m=='R':
    i=int(span=='B')
    for o,p,g,h in product((M,T) if i else (0,M),(M,M+C),chain(5,w),(0,u)):
     x=o+i*C
     v.add((x+2*g[i],x+R+2*g[2+i],o+2*R+2*g[4]+2*h,
            p+2*g[1-i],p+R+2*g[3-i],0))
   else:
    assert m in 'GU'
    for o,g,h,z in product((M,T),chain(3,w),(0,u),(24*D//25,26*D//25)):
     v.add((o+C+2*g[0],o+C+R+2*g[1],o+2*R+2*g[2]+2*h,0,0,z))
 return np.array(sorted(v),dtype=np.int64)

@lru_cache(None)
def prep(tag):
 x={'A':(0,70),'B':(70,100),'C':(100,120),'D':(120,200),'E':(200,2000),
    'T':(960,1040),'F':(0,0),'Y':(0,0)}[tag]
 if tag=='Y':
  c=[(0,1,39,161),(1,2,360,401),(3,4,360,401),(1,3,0,241),(2,4,0,241),
     (0,4,0,640),(0,3,39,280)]
 else:
  c=[(0,1,120,280),(1,2,360,401),(3,4,360,401),(1,3,0,40),(2,4,0,40),
     (0,4,0,640),(0,3,0,280),(1,4,360,401),(3,2,360,401)]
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
  d=F({'A':5,'B':2}.get(span,0),12) if m=='X' else F(0)
  return F(int(diff[i,j]),D)/min((i%L)+1-d*(ix[i]<=i%L),L-j%L-d*(ix[j]>=j%L))
 g=[[max(gap(i,j),gap(j,i)) for j in range(4*L)] for i in range(4*L)]
 val=min(max(g[i][j],g[i][k],g[j][k]) for i,j,k in combinations(range(4*L),3))
 assert first>=2*delta and val>=delta,(line,first,val)
 print(m,l,span,first,val)
 return first,val,4*L*(4*L-1)*(4*L-2)//6
lines=Path(__file__).with_name('forest-151.md').read_text().split(chr(96)*3)[1].strip().splitlines()
data=[row(s) for s in lines]
print(min(x for x,y,n in data),min(y for x,y,n in data),sum(n for x,y,n in data))
for m in 'YXR NFTGU'.replace(' ',''):
 S=[a for a,s in zip(data,lines) if s[0]==m]
 print(m,len(S),min(x for x,y,n in S),min(y for x,y,n in S),sum(n for x,y,n in S))
assert len(lines)==45 and sum(n for x,y,n in data)==48632
assert min(x for x,y,n in data)==F(17281,72000) and min(y for x,y,n in data)==delta
p=F(1,151); j=F(1,10**6); h=F('.06')
assert 2*h<=delta
assert 8*F('1.824')>=F('14.59')
assert all(F(x)-n*p-4*j>F('.575')*h for x,n in [('.088',8),('.055',3)])
assert F('3.01')-F('1.482')+2*h<=F('1.648')
assert F('.825')+3*p<F('.91')
assert F('.40')>49*p+F(3,2)*j and F('.315')>46*p+2*j
assert F('1.482')-F('.176')>4*h
assert F('.15')*40>=6
assert (1-26*p)/8>11*p+j
assert (1-F('105.8')*p-8*j)/23>p
assert F('.279')>40*p+13*j
assert F('.020')>3*p+2*j
Q=F(2892,72000); Z=F(8646,72000); r=F(477,72000)
assert p+2*j<r
assert F('.5')-33*p-3*j>6*(p+Q/3+j)+3*p
assert 5*p+3*j<Q and 1-3*p-10*j>F('.912')
R=(1+2*Q)/3+j
assert R-3*j>F('.360')+2*j
assert F(1,3)-20*r-4*Q/3-4*j>F('.147')
assert F('.039')<Z-2*Q and Z-2*Q+6*r<F('.08')
assert F(1,6)-10*r-2*Q/3-(Z-2*Q)-2*j>F('.033')
assert 2*R+6*r+2*j<F('.762')
assert Z+6*r+4*j<F('.161') and Z-8*j>F('.120')
assert Z+24*r+8*j<F('.280') and Z+24*r+R+8*j<F('.640')
assert R+6*r+2*j<F('.401')
assert 2*Q+24*r+4*j<F('.241') and 6*r+2*j<F('.040')
assert 13*j<F(1,72000)
assert h-j>F('.05999')>9*p+12*j
print('All rational checks passed.')


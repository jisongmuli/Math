"""Exact arithmetical check of the 149p shallow-component lemma. No tree enumeration."""
from itertools import product,combinations
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import numpy as np

D=2592000
delta=F(121,1000)
def chain(n,hi):
 return [(0,)*z+(hi,)*(n-z) for z in range(n+1)]

def chains(n,w,t):
 k=2 if n==6 else 1
 v=min(t,w)
 return [p+(w,)*j for j in range(k+1) for p in chain(n-j,v)]

@lru_cache(None)
def ordinary(m,span):
 v=set()
 Q=3210*36
 r=484*36
 for a,b,t in [(0,0,0),(r,0,0),(r,0,r),(0,r,0)]:
  M=8796*36-2*Q+6*b-2*t
  for u,w in [(0,0),(8*a,0),(8*a,2*a+2*b),(0,2*a+2*b),(8*a,2*a+3*b),(7*a,3*a+3*b),(0,3*a+3*b)]:
   R=(D+2*Q)//3
   T=R-2*(u+w+Q)
   C=R-T
   assert 0<M<T
   if m=='N':
    yy={'A':[(0,0),(M,M)],
        'C':list(product((0,M),(M,T))),'D':[(M,M),(T,T)]}[span]
    for (o,p),g,h in product(yy,chains(6,w,2*(a+b)),chain(2,u)):
     x=o+(C if span=='D' else 0)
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
    for o,g,h,z in product((M,T),chains(3,w,2*(a+b)),(0,u),(959*D//1000,1041*D//1000)):
     v.add((o+C+2*g[0],o+C+R+2*g[1],o+2*R+2*g[2]+2*h,0,0,z))
 return np.array(sorted(v),dtype=np.int64)

@lru_cache(None)
def prep(tag):
 x={'A':(0,120),'B':(120,200),'C':(200,2000),
    'T':(959,1041),'F':(0,0),'Y':(0,0)}[tag]
 if tag=='Y':
  c=[(0,1,19,163),(1,2,363,404),(3,4,363,404),(1,3,0,252),(2,4,0,252),
     (0,4,0,635),(0,3,19,271)]
 else:
  c=[(0,1,122,271),(1,2,363,404),(3,4,363,404),(1,3,0,41),(2,4,0,41),
     (0,4,0,635),(0,3,0,271),(1,4,363,404),(3,2,363,404)]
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
  d=F(int(span=='A'),121) if m=='X' else F(0)
  return F(int(diff[i,j]),D)/min((i%L)+1-d*(ix[i]<=i%L),L-j%L-d*(ix[j]>=j%L))
 g=[[max(gap(i,j),gap(j,i)) for j in range(4*L)] for i in range(4*L)]
 val=min(max(g[i][j],g[i][k],g[j][k]) for i,j,k in combinations(range(4*L),3))
 assert first>=2*delta and val>=delta,(line,first,val)
 print(m,l,span,first,val)
 return first,val,4*L*(4*L-1)*(4*L-2)//6
lines=Path(__file__).with_name('forest-149.md').read_text().split(chr(96)*3)[1].strip().splitlines()
data=[row(s) for s in lines]
print(min(x for x,y,n in data),min(y for x,y,n in data),sum(n for x,y,n in data))
for m in 'YXR NFTGU'.replace(' ',''):
 S=[a for a,s in zip(data,lines) if s[0]==m]
 print(m,len(S),min(x for x,y,n in S),min(y for x,y,n in S),sum(n for x,y,n in S))
assert len(lines)==36 and sum(n for x,y,n in data)==35720
assert min(x for x,y,n in data)==F(17783,72000) and min(y for x,y,n in data)==delta
p=F(1,149);j=F(1,10**6);h=F('.0605')
assert 2*h<=delta and F('.163')/F('.4185')<F('.390')
assert 8*F('1.822')>=F('14.576')
assert all(F(x)-n*p-4*j>F('.5815')*h for x,n in [('.089',8),('.060',3)])
assert F('3.024')-F('1.5')+2*h<=F('1.645')
assert F('.825')+3*p<F('.91')
assert F('.40')>49*p+F(3,2)*j and F('.308')>45*p+2*j
assert F('1.20')-F('.178')>4*h
assert F('.142')-j>2*h and F('.163')*37>=6
assert (1-26*p)/8>11*p+j
assert (1-F('105.8')*p-8*j)/23>p
assert max(14*p+19*j,6*p+F('.077875')+2*j)<F('.119')
assert F('.0205')>3*p+2*j
Q=F(3210,72000); Z=F(8796,72000); r=F(484,72000)
assert p+3*j<r
assert F('.5')-30*p-30*j>6*(4*p/3+Q/3+j)+3*p
assert 5*p+3*j<Q and 1-4*p-10*j>F('.881')
R=(1+2*Q)/3+j
assert R-3*j>F('.363')+2*j
assert F(1,3)-20*r-4*Q/3-4*j>F('.139')
assert F('.019')<Z-2*Q-2*r and Z-2*Q+6*r<F('.074')
assert F(1,6)-10*r-2*Q/3-(Z-2*Q)-2*j>F('.034')
assert 2*R+4*p+2*j<F('.754')
assert Z+6*r+4*j<F('.163') and Z-8*j>F('.122')
assert max(9*p+15*j,11*p+6*j,(9-F(46,33))*p+F(7,11)*F('.5815')*h+8*j)<F('.074')
assert Z+F('.148')+8*j<F('.271') and Z+F('.148')+R+8*j<F('.635')
assert R+6*r+2*j<F('.404')
assert 2*Q+24*r+4*j<F('.252') and 6*r+2*j<F('.041')
assert 13*j<F(1,72000)
assert h-j>F('.06049')>9*p+12*j
print('All rational checks passed.')


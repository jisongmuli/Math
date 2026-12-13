"""Exact integral verification of the mixed 3/2-column certificate. No tree enumeration."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
from functools import lru_cache
import numpy as np

D=2592000
delta=F(57,500)
def chain(n,lo,hi):
 return [(lo,)*z+(hi,)*(n-z) for z in range(n+1)]
@lru_cache(None)
def ordinary(m,span):
 cross=span=='C'
 ia,ib=(24,24) if cross else map(int,span[:5].split('-'))
 assert 0<=ia<=ib<=36 and (cross or ib<=24 or ia>=22)
 late=ia>=22 and not cross
 r=456*36
 v=set()
 for a,b in [(0,0),(r,0),(0,r)]:
  for U,V,Q in product((0,8*a),(0,3*(a+b)),(945*36,max(945*36,5*b))):
   R=D//3+2*Q//3
   T=D//3-2*(U+V)-4*Q//3
   W=2*(U+V+Q)
   assert T%36==0
   for al,g in product((ia,ib),chain(6 if m=='N' else 5,0,V)):
    o=al*T//36-(b if cross else 0)
    u=o+(W if late else 0);v0=o+(W if late or cross else 0)
    if m=='N':
     for z in chain(2,0,U):
      v.add((u+2*g[0],u+R+2*g[2],o+2*R+2*g[4]+2*z[0],
             v0+2*g[1],v0+R+2*g[3],o+2*R+2*g[5]+2*z[1]))
    else:
     i=int(late)
     for s,h in product((0,W//2) if span.endswith('a') else (W//2,W) if span.endswith('b') else (0,3*W//4) if span.endswith('c') else (3*W//4,W) if span.endswith('d') else (0,W),(0,U)):
      p=24*T//36-b+s
      v.add((u+2*g[i],u+R+2*g[i+2],o+2*R+2*g[4]+2*h,
             p+2*g[1-i],p+R+2*g[3-i],0))
 return np.array(sorted(v),dtype=np.int64)

@lru_cache(None)
def prep(tag):
 x={'A':(0,70),'B':(70,100),'C':(100,110),'D':(110,200),'E':(200,2000),'T':(962,1038),'F':(0,0)}[tag]
 xi=(117,309)
 c=[(0,1,*xi),(1,2,342,393),(3,4,342,393),(1,3,0,38),(2,4,0,38),(0,4,0,657),(0,3,0,309),(1,4,342,393),(3,2,342,393)]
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
 L={'F':2,'T':3,'X':5,'N':6,'J':6}[m]
 isO=m in 'NJ'
 a=ordinary(m,span) if isO else prep(span if m=="X" else m)
 vec=np.eye(7,dtype=np.int64)
 unit=vec[0]
 v=vec[1:]
 if isO:
  olds=[unit+q for q in v[:3]]+[unit-q for q in v[:3]]
  news=[unit+q for q in v[3:]] if m=='N' else [unit-v[3],unit+v[3],unit+v[4]]
 else:
  olds=[unit-v[0],unit+v[0],unit+v[1],unit-v[1]]
  news=[unit-v[2],unit+v[2],unit+v[3]]
 sigma=olds[2]-olds[l]
 olds.pop(l)
 cuts=[];ix=[]
 for t in trial:
  z=list(map(int,t))
  if m in 'FT':w=olds+([v[4]] if m=='T' else [])
  else:
   j,*z=z;assert 0<=j<3
   w=[news[j]]+olds+([v[4]] if m=='X' else [])
  assert sorted(z)==list(range(len(w)))
  ix.extend([z.index(4) if m=="X" else -1]*L)
  cuts.extend(np.cumsum([w[j] for j in z],axis=0)[:L])
 def minimum(forms):
  f=np.asarray(forms,dtype=np.int64)
  out=f[:,0]*D+np.min(a@f[:,1:].T,axis=0)
  if isO:out-=np.abs(f[:,1:]).sum(axis=1)*36
  return out
 first=F(int(min(minimum([w-sigma for w in cuts[::L]]))),D)
 diff=minimum([w-z for w in cuts for z in cuts]).reshape((4*L,4*L))
 def gap(i,j):
  d=F({'A':22,'B':7,'C':2}.get(span,0),57) if m=='X' else F(0)
  return F(int(diff[i,j]),D)/min((i%L)+1-d*(ix[i]<=i%L),L-j%L-d*(ix[j]>=j%L))
 g=[[max(gap(i,j),gap(j,i)) for j in range(4*L)] for i in range(4*L)]
 val=min(max(g[i][j],g[i][k],g[j][k]) for i,j,k in combinations(range(4*L),3))
 assert first>=2*delta and val>=delta,(line,first,val)
 print(m,l,span,first,val)
 return first,val,4*L*(4*L-1)*(4*L-2)//6
lines=Path(__file__).with_name('forest-158.md').read_text().split(chr(96)*3)[1].strip().splitlines()
data=[row(s) for s in lines]
print(min(x for x,y,n in data),min(y for x,y,n in data),sum(n for x,y,n in data))
for m in 'NJFTX':
 S=[a for a,s in zip(data,lines) if s[0]==m]
 print(m,len(S),min(x for x,y,n in S),min(y for x,y,n in S),sum(n for x,y,n in S))
assert len(lines)==54 and sum(n for x,y,n in data)==84720
assert min(x for x,y,n in data)==F(18223,72000) and min(y for x,y,n in data)==F(57,500)
p=F(1,158);k=10**6;j=F(1,k);h=F('.057')
assert 2*h<=delta
assert 8*F('1.832')>=F('14.65')
assert all(F(x)-n*p-4*j>F('.57')*h for x,n in [('.084',8),('.07',3)])
assert F('2.95')-F('1.42')+2*h<=F('1.644')
assert F('.825')+3*p<F('.90')
assert F('.40')>52*p+F(3,2)*j and F('.325')>49*p+2*j
assert F('1.42')-F('.168')>4*h
assert F('.14')*43>6
assert (1-26*p)/8>11*p+j
assert (1-F('40.7')*p-8*(11*p+j))/23>p
assert F('.279')>44*p+5*j
assert F('.019')>3*p+2*j
assert F('.5')-33*p-3*j>6*(p+F('.004375')+j)+3*p
assert 1-3*p-10*j>F('.916')
r=F(456,72000)
assert p<r
for a,b in [(0,0),(r,0),(0,r)]:
 for q in [F('.013125')-2*j,F('.013125')+F(1335,456)*b+j]:
  R=F(1,3)+F(2,3)*q
  V=3*(a+b)
  Z=2*a+3*b
  T=F(1,3)-2*(8*a+V)-F(4,3)*q-j/3
  assert R-j/3>F('.342') and T>F('.1764')
  assert 2*R+2*(8*a+V)+2*j<F('.824')
  assert F(2,3)*T-b>F('.117')
  assert R-T/3-b+2*Z+4*j<F('.309')
  assert 2*R-T/3-b+2*Z+4*j<F('.657')
  assert R-j/3-2*j>F('.342') and R+2*V+2*j<F('.393')
assert F(2,3)-p/F('.1764')>F(22,36)
assert 6*p+2*j<F('.038')
assert 13*j<F(1,72000)
assert h-j>F('.05699')>9*p+12*j
print('All rational checks passed.')

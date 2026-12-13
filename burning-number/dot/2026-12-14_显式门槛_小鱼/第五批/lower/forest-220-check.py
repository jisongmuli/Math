"""Exact integral verification of the mixed 3/2-column certificate. No tree enumeration."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
from functools import lru_cache
import numpy as np

D=2592000
delta=F('0.09')
def chain(n,lo,hi):
 return [(lo,)*z+(hi,)*(n-z) for z in range(n+1)]
@lru_cache(None)
def ordinary(m,span):
 flag=span[5:];ia,ib=map(int,span[:5].split('-'));assert 0<=ia<ib<=12
 r=328*36
 v=set()
 for a,b in [(0,0),(r//2,r//2) if flag=="B" else (r,0),(0,r)]:
  for j,V,Q in product((0,2,11,12),(0,2*a+3*b,3*(a+b)),(-3*a,5*b)):
   U=j*a;M=(j//3)*a
   P=D//3+2*Q//3
   t=D//3-2*(U+V)-4*Q//3
   assert t%12==0
   for al,g,w in product((ia,ib),chain(6 if m=='N' else 5,0,min(V,2*a+3*b) if flag in ['B','G'] else V),chain(2,0,M)):
    o=al*t//12
    if m=='N':
     for z in chain(2,M,M if flag=="H" else U):
      v.add((o+2*g[0],o+P+2*g[2]+2*w[0],o+2*P+2*g[4]+2*z[0],
             o+2*g[1],o+P+2*g[3]+2*w[1],o+2*P+2*g[5]+2*z[1]))
    else:
     for s,h in product((0,2*(U+V+Q)),(M,U)):
      v.add((o+2*g[0],o+P+2*g[2]+2*w[0],o+2*P+2*g[4]+2*h,
             t+s+2*g[1],t+s+P+2*g[3]+2*w[1],0))
 return np.array(sorted(v),dtype=np.int64)

@lru_cache(None)
def prep(tag):
 alpha={'A':(196,250),'B':(250,276),'C':(276,376),'D':(276,376),'E':(250,276),'F':(250,276),'G':(250,376)}.get(tag,(196,376))
 gap={'B':(324,356),'C':(324,356),'D':(356,388),'E':(356,388),'F':(356,388),'G':(356,388)}.get(tag,(324,388))
 x={'E':(0,50),'F':(50,100),'H':(100,2000),'I':(100,150),'J':(150,200),'K':(200,500),'L':(500,2000),'T':(970,1030),'-':(0,0)}.get(tag,(0,100))
 c=[(0,1,*alpha),(1,2,*gap),(3,4,324,388),(1,3,0,28),(2,4,0,55),(0,4,0,725),(0,3,0,376)]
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
 a=ordinary(m,span) if isO else prep('T' if m=='T' else span)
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
  d=F(4,9) if span=='E' else F(0)
  return F(int(diff[i,j]),D)/min((i%L)+1-d*(ix[i]<i%L),L-j%L+1-d*(ix[j]>=j%L))
 g=[[max(gap(i,j),gap(j,i)) for j in range(4*L)] for i in range(4*L)]
 val=min(max(g[i][j],g[i][k],g[j][k]) for i,j,k in combinations(range(4*L),3))
 assert first>=3*delta and val>=delta,(line,first,val)
 print(m,l,span,first,val)
 return first,val,4*L*(4*L-1)*(4*L-2)//6
lines=Path(__file__).with_name('forest-220.md').read_text().split(chr(96)*3)[1].strip().splitlines()
data=[row(s) for s in lines]
print(min(x for x,y,n in data),min(y for x,y,n in data),sum(n for x,y,n in data))
for m in 'NJFTX':
 S=[a for a,s in zip(data,lines) if s[0]==m]
 print(m,len(S),min(x for x,y,n in S),min(y for x,y,n in S),sum(n for x,y,n in S))
assert len(lines)==58 and sum(n for x,y,n in data)==88396
assert min(x for x,y,n in data)==F(6511,24000) and min(y for x,y,n in data)==F(721,8000)
p=F(1,220);k=10**6;j=F(1,k);h=F('.045')
assert 8*F('1.81')+4*F('1.466')-12*2*h>F('19.26')
assert all(F(x)-n*p-5*j>F(13,10)*h for x,n in [('.095',8),('.080',4),('.075',3)])
assert all(2*v-3*(v//3)<=13 for v in range(13))
assert F('2.66')-F('1.63')+2*h<=F('1.12')
assert F('1.79')-F('.60')+2*h<=F('1.28')
assert F('.675')+3*p<F('.689')
assert F('.33')>69*p+F(3,2)*j and F('.45')>74*p+2*j
assert 3*p+10*j<F('.02')
assert F('.30')>4*h
assert (1-31*p)/8>15*p+j
assert (1-F('44.7')*p-8*(15*p+j))/23>p
assert F('.275')>60*p+5*j
assert F('.015')>3*p+2*j
assert F(1,3)-2*p-j>F('.324')
assert F(1,3)+F(28,3)*p+3*j<F('.376')
assert F(1,3)-30*p-2*j>F('.196')
assert F(2,3)+F(38,3)*p+4*j<F('.725')
assert F(1,3)+12*p+j<F('.388')
assert 6*p+2*j<F('.028') and 12*p+2*j<F('.055')
assert F(5,6)+15*p+5*j<F('.96')
assert F(7,9)+(F(8,3)+F(76,9))*p/2+5*j<F('.81')
assert p<F(328,72000)
assert 10*j<F(1,72000)
assert h-j>F('.04499')>F(19,2)*p+50*j
print('All rational checks passed.')


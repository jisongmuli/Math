"""Exact integral verification of the mixed 3/2-column certificate. No tree enumeration."""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations,product
from functools import lru_cache
import numpy as np

D=2592000
delta=F('0.111')
def chain(n,lo,hi):
 return [(lo,)*z+(hi,)*(n-z) for z in range(n+1)]
@lru_cache(None)
def ordinary(m,span):
 cross=span=='C'
 ia,ib=(8,8) if cross else map(int,span.split('-'))
 assert 0<=ia<=ib<=12 and (cross or ib<=8 or ia>=8)
 late=ia>=8 and not cross
 r=442*36
 v=set()
 for a,b in [(0,0),(r,0),(0,r)]:
  for U,V,Q in product((0,8*a),(0,3*(a+b)),(0,5*b)):
   R=D//3+2*Q//3
   T=D//3-2*(U+V)-4*Q//3
   W=2*(U+V+Q)
   assert T%12==0
   for al,g in product((ia,ib),chain(6 if m=='N' else 5,0,V)):
    o=al*T//12
    u=o+(W if late else 0);v0=o+(W if late or cross else 0)
    if m=='N':
     for z in chain(2,0,U):
      v.add((u+2*g[0],u+R+2*g[2],o+2*R+2*g[4]+2*z[0],
             v0+2*g[1],v0+R+2*g[3],o+2*R+2*g[5]+2*z[1]))
    else:
     i=int(late)
     for s,h in product((0,W),(0,U)):
      p=2*T//3+s
      v.add((u+2*g[i],u+R+2*g[i+2],o+2*R+2*g[4]+2*h,
             p+2*g[1-i],p+R+2*g[3-i],0))
 return np.array(sorted(v),dtype=np.int64)

@lru_cache(None)
def prep(tag):
 x={'A':(0,70),'B':(70,100),'C':(100,110),'D':(110,2000),'T':(962,1038),'F':(0,0)}[tag]
 xi=(132,306)
 c=[(0,1,*xi),(1,2,333,391),(3,4,333,391),(1,3,0,37),(2,4,0,37),(0,4,0,660),(0,3,0,306)]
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
  d=F({'A':41,'B':11,'C':1}.get(span,0),111) if m=='X' else F(0)
  return F(int(diff[i,j]),D)/min((i%L)+1-d*(ix[i]<=i%L),L-j%L-d*(ix[j]>=j%L))
 g=[[max(gap(i,j),gap(j,i)) for j in range(4*L)] for i in range(4*L)]
 val=min(max(g[i][j],g[i][k],g[j][k]) for i,j,k in combinations(range(4*L),3))
 assert first>=2*delta and val>=delta,(line,first,val)
 print(m,l,span,first,val)
 return first,val,4*L*(4*L-1)*(4*L-2)//6
lines=Path(__file__).with_name('forest-163.md').read_text().split(chr(96)*3)[1].strip().splitlines()
data=[row(s) for s in lines]
print(min(x for x,y,n in data),min(y for x,y,n in data),sum(n for x,y,n in data))
for m in 'NJFTX':
 S=[a for a,s in zip(data,lines) if s[0]==m]
 print(m,len(S),min(x for x,y,n in S),min(y for x,y,n in S),sum(n for x,y,n in S))
assert len(lines)==45 and sum(n for x,y,n in data)==69156
assert min(x for x,y,n in data)==F(8921,36000) and min(y for x,y,n in data)==F(111,1000)
p=F(1,163);k=10**6;j=F(1,k);h=F('.0555')
assert 8*F('1.836')>=F('14.68')
assert all(F(x)-n*p-4*j>F('.57')*h for x,n in [('.082',8),('.08',3)])
assert F('2.92')-F('1.40')+2*h<=F('1.631')
assert F('.825')+3*p<F('.90')
assert F('.40')>52*p+F(3,2)*j and F('.34')>49*p+2*j
assert F('1.40')-F('.164')>4*h
assert F('.14')*43>6
assert (1-26*p)/8>11*p+j
assert (1-F('40.7')*p-8*(11*p+j))/23>p
assert F('.275')>44*p+5*j
assert F('.019')>3*p+2*j
assert F(1,3)-j>F('.333')
assert F(1,3)+F(28,3)*p+j<F('.391')
assert F(1,3)-22*p-2*j>F('.198')
assert F(2,3)+22*p+4*j<F('.802')
assert F(2,9)+F(122,9)*p+6*j<F('.306')
assert F(5,9)+F(152,9)*p+6*j<F('.660')
assert 6*p+2*j<F('.037')
assert p<F(442,72000)
assert 10*j<F(1,72000)
assert h-j>F('.05549')>9*p+12*j
print('All rational checks passed.')

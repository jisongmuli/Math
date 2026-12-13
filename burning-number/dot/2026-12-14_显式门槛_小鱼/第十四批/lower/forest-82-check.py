"""Exact arithmetical check of the 82p shallow-component lemma. No tree enumeration."""
from itertools import product,combinations
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import numpy as np

D=2592000
delta=F('0.112')
def chain(n,hi):
 return [(0,)*z+(hi,)*(n-z) for z in range(n+1)]

def chains(n,w,t):
 k=2 if n==6 else 1
 v=min(t,w)
 return [p+(w,)*j for j in range(k+1) for p in chain(n-j,v)]

@lru_cache(None)
def ordinary(m,span,l):
 v=set()
 Q0=990*36
 r=879*36
 s=562*36
 for a,b,t,e in [(a,b,t,e) for b in (0,246*36,s,750*36) for a in (0,r-b) for t in {0,a} for e in [0]]:
  Q=max(Q0,4*b+6*36)
  gcap=2*a+(3 if b<=s else 2)*b
  M=8066*36-2*Q+6*b-2*t+2*e
  for u,w in [(0,0),(6*a,0),(6*a,2*a+2*b),(0,2*a+2*b),(0,2*a+3*b),(6*a,2*a+3*b),(5*a,3*a+3*b),(0,3*a+3*b)]:
   if u<t:u=t
   R=(D+2*Q)//3
   T=R-2*(u+w+Q)
   C=R-T
   assert 0<M<T
   if m=='N':
    mid=(2*M+T)//3
    yy={'A':[(0,0),(M,M)],'C':list(product((0,M),(M,T))),
        'D':[(M,M),(mid,mid)] if m=='N' and l==2 else [(M,M),(T,T)],'E':[(mid,mid),(T,T)]}[span]
    for (o,p),g,h in product(yy,chains(6,w,gcap),chain(2,u)):
     x=o+(C if span in 'DE' else 0)
     y=p+(C if span in 'CDE' else 0)
     v.add((x+2*g[0],x+R+2*g[2],o+2*R+2*g[4]+2*h[0],
            y+2*g[1],y+R+2*g[3],p+2*R+2*g[5]+2*h[1]))
   elif m=='R':
    i=int(span=='B')
    for o,p,g,h in product((M,T) if i else (0,M),(M,M+C),chains(5,w,gcap),(0,u)):
     x=o+i*C
     v.add((x+2*g[i],x+R+2*g[2+i],o+2*R+2*g[4]+2*h,
            p+2*g[1-i],p+R+2*g[3-i],0))
   else:
    assert m in 'GU'
    for o,g,h,z in product((M,T),chains(3,w,gcap),(0,u),(914*D//1000,1086*D//1000)):
     v.add((o+C+2*g[0],o+C+R+2*g[1],o+2*R+2*g[2]+2*h,0,0,z))
 return np.array(sorted(v),dtype=np.int64)

@lru_cache(None)
def prep(tag):
 x={'A':(0,112),'B':(112,200),'C':(200,2000),
    'T':(914,1086),'F':(0,0),'Y':(0,0)}[tag]
 if tag=='Y':
  c=[(0,1,55,161),(1,2,342,411),(3,4,342,411),(1,3,0,281),(2,4,0,281),
     (0,4,0,664),(0,3,55,323)]
 else:
  c=[(0,1,112,323),(1,2,342,411),(3,4,342,411),(1,3,0,49),(2,4,0,49),
     (0,4,0,664),(0,3,0,323),(1,4,342,411),(3,2,342,411)]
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
 a=ordinary(m,span,l) if isO else prep(span if m=="X" else m)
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
   if (m=='N' and span in 'CDE') or (m=='R' and span=='B'):assert j>0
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
lines=Path(__file__).with_name('forest-82.md').read_text().split(chr(96)*3)[1].strip().splitlines()
data=[row(s) for s in lines]
print(min(x for x,y,n in data),min(y for x,y,n in data),sum(n for x,y,n in data))
for m in 'YXR NFTGU'.replace(' ',''):
 S=[a for a,s in zip(data,lines) if s[0]==m]
 print(m,len(S),min(x for x,y,n in S),min(y for x,y,n in S),sum(n for x,y,n in S))

assert len(lines)==37 and sum(n for x,y,n in data)==37744
assert min(x for x,y,n in data)==F(49061,216000) and min(y for x,y,n in data)==F(14,125)
p=F(1,82);j=F(1,10**8);h=F('.056');J=F('.01039')
assert 2*h<=delta and F('.135')/F('.4325')<F('.313')
assert F('.100')-6*J-4*j>F('.5675')*h
assert (h+6*j)/F('.27')<F('.20741')
assert F('.258')>8*p+11*j and F('.2853')>6*p+2*j+F('.20741') and F('.358')>8*p+2*j+F('.20741')
assert F('13.7')+max(2*p,2*h+j)<14 and F('.46')+2*p<F('.49')
assert max(62*p,F('63.7')*p)+60*j<1
assert 10*p+10*j<F('.125')
assert max(12*p+19*j,6*p+F('.083334')+2*j)<F('.166')
assert 12*(J-F(562,72000))+6*p+j<F('.1095')
assert F('.025')>2*p+2*j
Q=F(990,72000); Z=F(8066,72000); r=F(879,72000); s=F(562,72000); e=F(6,72000);m=F(750,72000)
assert p+3*j<r and J<m
assert F('.5')>max(32*p+2*Q,32*p+2*e)+36*j
assert 3*j<e and 1-4*p-10*j>F('.900')
R=(1+2*(4*m+e))/3+j
assert (1+2*Q)/3-2*j>F('.342')+2*j
assert F(1,3)-16*r-4*(4*m+e)/3-4*j>F('.082')
assert F('.060')<Z-2*Q-2*r and Z-2*e<F('.113')
assert F(1,3)-16*r+2*Q/3-Z-3*j>F('.035')
assert 2*R+4*p+2*j<F('.779') and 2*R+6*p+2*j<F('.800')
assert Z+4*p+4*j<F('.161') and Z-8*j>delta
C=F('.5675')*h
U=max(7*p+J+15*j,4*p+5*J+6*j,5*p+3*J+C/3+8*j)
V=max((17*p+11*J)/3+15*j,4*p+16*J/3+6*j,13*p/3+5*J+C/9+8*j)
assert U<F('.103') and Z+2*U+8*j<F('.323')
assert Z+2*U+F('.3425')+9*j<F('.664') and Z+2*V+F(1,3)+2*e/3+9*j<F('.664')
assert R+4*p+2*j<F('.411')
assert max(2*Q,2*e)+20*r+4*j<F('.281') and 4*p+2*j<F('.049')
assert F('.342')>=3*delta and F('.279')>2*delta
assert 13*j<F(1,72000)
assert h-j>F('.05599')>F('4.5')*p+6*j
assert 2*F('.18551')+j<F('.46') and 10*p+3*j<F('.46')
print('All rational checks passed.')

"""Independent exact corner check for the 360-component criterion."""
from pathlib import Path
from itertools import product, combinations, accumulate
from fractions import Fraction as F
total=0; ncorner=0
def run(s):
 global total,ncorner
 key,l,*tokens=s.split()
 mode=key[0]
 l=int(l); assert len(tokens)==4
 L=dict(N=6,J=6,F=4,X=7,T=5)[mode]
 N=4*L
 O=[(0,2016),(-3888,1368),(-4536,3888)]
 P=[(0,2016),(-3888,1368),(-4536,720)]
 limits=[(0,24000 if mode in 'NJ' else 11664),(0,11664),(69840,74160)]+(O if mode in 'NJ' else P)+(O if mode=='N' else P)
 if key.endswith("-"):limits[0]=(0,12000)
 if key.endswith("+"):limits[0]=(12000,24000)
 if key=='N1':limits[0]=(0,6000)
 if key=='N2':limits[0]=(6000,12000)
 def corners():
  if mode!='X':
   for v in product(*limits):yield tuple(3*e for e in v)
   return
  vecs=set()
  # 216000/360 = 600
  for A,B in [(0,0),(600,0),(0,600)]:
   for U,M,L in product({0,26*A},{0,2*A//3},{0,3*A+5*B}):
    for z,t,x in product(range(7),{0,2*(U+3*A+7*B)},{0,432000}):
     g=[0]*z+[L]*(6-z)
     E=[2*g[2*i+r]-(2*U*(i>0)+2*i*L)//3-2*M*(i==2) for r in range(2) for i in range(3)]
     for e in product((0,3),repeat=6):
      vecs.add((t,0,x,*[a+b for a,b in zip(E,e)]))
  yield from vecs
 diffs=[[10**9]*N for i in range(N)]; smallest=10**9
 for corner in corners():
  ncorner+=1
  t,u,x,*errs=corner
  ow=[216000+t+72000*i+errs[i] for i in range(3)];cw=[432000-w for w in ow]
  nw=[216000+(u if mode=='J' else t)+72000*i+errs[i+3] for i in range(3)]
  a=ow[:l]+ow[l+1:]+cw
  cuts=[]
  for tok in tokens:
   z=list(map(int,tok))
   if mode in "FT": ff=a+([x] if mode=="T" else [])
   else:
    sel,*z=z; assert 0<=sel<3; ff=[nw[sel]]+a+([x] if mode=='X' else [])
   assert len(z)==len(ff) and set(z)==set(range(len(ff)))
   p=list(accumulate(ff[i] for i in z))
   smallest=min(smallest,p[0]);cuts+=p[:L]
  assert len(cuts)==N
  for i,v in enumerate(cuts):
   ds=diffs[i]
   for j,w in enumerate(cuts):
    if ds[j]>v-w:ds[j]=v-w
 mins=[[F(v,min((i%L)+1,L-j%L+1)) for j,v in enumerate(row)] for i,row in enumerate(diffs)]
 gap=F(10**6)
 for i,j,k in combinations(range(N),3):
  total+=1
  r=max(mins[i][j],mins[j][i],mins[i][k],mins[k][i],mins[j][k],mins[k][j])
  gap=min(gap,r)
 assert smallest>=[211680,146880,73440][l] and gap>=15900
 print(key,l,'first',F(smallest,216000),'gap',gap/216000)
for line in Path(__file__).with_name("forest-360.md").read_text().split(chr(96)*3)[1].strip().splitlines():run(line)
print(total,ncorner)




assert ncorner==40064 and total==41240
k=10**6
j=F(1,k); p=F(1,360); h=F('.0368')
assert 18*F('1.800')+8*F('1.459')-26*2*h>F('42.15')
assert all(F(x)-n*p-5*j>F(13,10)*h for x,n in [('.100',18),('.0705',8),('.15',3)])
assert all(2*v-3*(v//3)<=28 for v in range(27))
assert F('.675')+3*p<F('.684')
assert F('.25')>85*p+F(3,2)*j
assert F('.30')>4*h
assert (1-53*p)/8>29*p+j
assert F('.5')>116*p+5*j
assert F('.015')>3*p+2*j
assert F('.017')>5*p+2*j
assert F(2,3)+10*p/3+j<F('.7295')
assert F(5,6)+29*p/3+2*j<F('.900')
assert F(1,3)-F('.300')>34*p/3+2*j
assert F(5,6)+64*p/3+j<F('.900')
assert F(2,3)+67*p/3+j<F('.7295')
assert 58*p<F('.162')
assert 10*p+5*j<F('.028')
assert 20*p/3+5*j<F('.019')
assert 58*p/3+5*j<F('.054')
assert 68*p/3<F('.063')
assert 10*p/3+5*j<F('.010')
assert 5*j<F(1,72000)
assert (1-j-58*p)/3>F('.279')
assert F(2,3)+58*p/3<F('.721')
assert F(1,3)+116*p/3<F('.441')
assert F('.279')>3*2*h
assert 2*F('.948')-F('.721')>5*2*h
assert F('.948')-F('.721')>3*2*h
assert F('1.018')-F('.721')>4*2*h
assert min(F('.98')-F('.721'),F('.68')-F('.441'),F('.34'))>6*h
assert h-j>F('.03679')>12*p
print("All constant margins valid.")


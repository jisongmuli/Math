"""Independent exact corner check for the 550-component criterion."""
from pathlib import Path
from itertools import product, combinations, accumulate
from fractions import Fraction as F
total=0; ncorner=0
def run(s):
 global total,ncorner
 mode,l,*tokens=s.split()
 l=int(l); assert len(tokens)==4
 L=dict(N=6,J=6,F=4,X=7)[mode]
 N=4*L
 O=[(0,1368),(-4320,936),(-4824,4320)]
 A=[(0,1368),(-4320,936),(-4824,504)]
 limits=[(0,24000 if mode in 'NJ' else 12888),(0,12888),(0,144000)]+(O if mode in 'NJ' else A)+(O if mode=='N' else A)
 diffs=[[10**9]*N for i in range(N)]; smallest=10**9
 for corner in product(*limits):
  ncorner+=1
  t,u,x,*errs=corner
  ow=[72000+t+24000*i+errs[i] for i in range(3)];cw=[144000-w for w in ow]
  nw=[72000+(u if mode=='J' else t)+24000*i+errs[i+3] for i in range(3)]
  a=ow[:l]+ow[l+1:]+cw
  cuts=[]
  for tok in tokens:
   z=list(map(int,tok))
   if mode=='F': ff=a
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
 assert smallest>=72000 and gap>=4560
 print(mode,l,'first',F(smallest,72000),'gap',gap/72000)
for line in Path(__file__).with_name("forest-550.md").read_text().split(chr(96)*3)[1].strip().splitlines():run(line)
print(total,ncorner)

assert ncorner==6144 and total==23652
k=10**6
j=F(1,k); p=F(1,550); h=F(19,600)
assert 31*F('1.804')+15*F('1.442')-46*2*h>F('74.64')
assert all(F(x)-n*p-5*j>F(13,10)*h for x,n in [('.098',31),('.074',15),('.15',3)])
assert F('.675')+3*p<F('.681')
assert F('.25')>99*p+F(3,2)*j
assert F('.30')>4*h
assert (1-85*p)/8>49*p+j
assert F('.5')>196*p+5*j
assert F(2,3)+10*p/3+j<F('.721')
assert F(5,6)+49*p/3+2*j<F('.902')
assert F(1,3)-F('.295')>55*p/3+2*j
assert F(5,6)+104*p/3+2*j<F('.902')
assert 98*p<F('.179')
assert 10*p+5*j<F('.019')
assert 20*p/3+5*j<F('.013')
assert 98*p/3+5*j<F('.060')
assert 110*p/3<F('.067')
assert 10*p/3+5*j<F('.007')
assert (1-j-98*p)/3>F('.273')
assert F(2,3)+98*p/3<F('.727')
assert F('.273')>8*h
assert h-j>F('.03166')>16*p
print("All constant margins valid.")


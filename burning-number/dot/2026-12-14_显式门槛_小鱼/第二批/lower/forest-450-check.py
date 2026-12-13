"""Independent exact corner check for the 450-component criterion."""
from pathlib import Path
from itertools import product, combinations, accumulate
from fractions import Fraction as F
total=0; ncorner=0
def run(s):
 global total,ncorner
 mode,l,*tokens=s.split()
 l=int(l); assert len(tokens)==4
 L=dict(N=6,J=6,F=4,A=7,B=7)[mode]
 N=4*L
 O=[(0,1656),(-3672,1080),(-4320,3672)]
 P=[(0,1656),(-3672,1080),(-4320,576)]
 if mode=='A':P=[(0,1656),(-2304,1080),(-2808,576)]
 if mode=='B':P=[(0,1296),(-3672,-792),(-4320,-1224)]
 limits=[(0,24000 if mode in 'NJ' else 7344 if mode=='A' else 10944),(0,10944),(0,144000)]+(O if mode in 'NJ' else P)+(O if mode=='N' else P)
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
    sel,*z=z; assert 0<=sel<3; ff=[nw[sel]]+a+([x] if mode in 'AB' else [])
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
 assert smallest>=[67680,47520,31680][l] and gap>=4954
 print(mode,l,'first',F(smallest,72000),'gap',gap/72000)
for line in Path(__file__).with_name("forest-450.md").read_text().split(chr(96)*3)[1].strip().splitlines():run(line)
print(total,ncorner)


assert ncorner==7680 and total==33480
k=10**6
j=F(1,k); p=F(1,450); h=F('.0344')
assert 21*F('1.812')+10*F('1.462')-31*2*h>F('50.53')
assert all(F(x)-n*p-5*j>F(13,10)*h for x,n in [('.094',21),('.067',10),('.15',3)])
assert F('.675')+3*p<F('.682')
assert F('.25')>89*p+F(3,2)*j
assert F('.30')>4*h
assert (1-61*p)/8>34*p+j
assert F('.5')>136*p+5*j
assert F('.0125')>5*p+2*j
assert F(2,3)+10*p/3+j<F('.731')
assert F(5,6)+34*p/3+2*j<F('.906')
assert F(1,3)-F('.298')>40*p/3+2*j
assert F(5,6)+74*p/3+j<F('.906')
assert F(2,3)+77*p/3+j<F('.731')
assert 68*p<F('.152')
assert 10*p+5*j<F('.023')
assert 20*p/3+5*j<F('.015')
assert 68*p/3+5*j<F('.051')
assert 80*p/3<F('.060')
assert 10*p/3+5*j<F('.008')
u=F('.035'); t=5*p-2*u/31
assert 2*(u+7*p)<F('.102')
assert 2*(u+5*p)/3<F('.032')
assert (2*u+20*p)/3<F('.039')
assert 2*t+5*j<F('.018')
assert (4*t-2*u)/3+5*j< -F('.011')
assert (2*t-2*u)/3+5*j< -F('.017')
assert (1-j-68*p)/3>F('.282')
assert F(2,3)+68*p/3<F('.718')
assert F(1,3)+136*p/3<F('.435')
assert F('.282')>3*2*h
assert 2*F('.975')-F('.718')>5*2*h
assert F('.975')-F('.718')>3*2*h
assert 1-F('.718')>4*2*h
assert min(F('.94')-F('.718'),F('.66')-F('.435'),F('.44'))>6*h
assert h-j>F('.03439')>15*p
print("All constant margins valid.")


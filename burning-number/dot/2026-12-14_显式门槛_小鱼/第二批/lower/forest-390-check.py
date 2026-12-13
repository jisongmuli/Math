"""Independent exact corner check for the 390-component criterion."""
from pathlib import Path
from itertools import product, combinations, accumulate
from fractions import Fraction as F
total=0; ncorner=0
def run(s):
 global total,ncorner
 key,l,*tokens=s.split()
 mode=key[0]
 l=int(l); assert len(tokens)==4
 L=dict(N=6,J=6,F=4,A=7,B=7)[mode]
 N=4*L
 O=[(0,1872),(-4104,1296),(-4608,4104)]
 P=[(0,1872),(-4104,1296),(-4608,648)]
 if mode=='A':P=[(0,1872),(-2304,1296),(-2952,648)]
 if mode=='B':P=[(0,1512),(-4104,-648),(-4608,-1152)]
 limits=[(0,24000 if mode in 'NJ' else 7632 if mode=='A' else 12240),(0,12240),(0,144000)]+(O if mode in 'NJ' else P)+(O if mode=='N' else P)
 if key.endswith("-"):limits[0]=(0,12000)
 if key.endswith("+"):limits[0]=(12000,24000)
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
 print(key,l,'first',F(smallest,72000),'gap',gap/72000)
for line in Path(__file__).with_name("forest-390.md").read_text().split(chr(96)*3)[1].strip().splitlines():run(line)
print(total,ncorner)



assert ncorner==8704 and total==37528
k=10**6
j=F(1,k); p=F(1,390); h=F('.0344')
assert 20*F('1.800')+10*F('1.462')-30*2*h>F('48.55')
assert all(F(x)-n*p-5*j>F(13,10)*h for x,n in [('.100',20),('.0705',10),('.15',3)])
assert all(2*v-3*(v//3)<=31 for v in range(31))
assert F('.675')+3*p<F('.683')
assert F('.25')>89*p+F(3,2)*j
assert F('.30')>4*h
assert (1-59*p)/8>33*p+j
assert F('.5')>132*p+5*j
assert F('.015')>5*p+2*j
assert F(2,3)+10*p/3+j<F('.731')
assert F(5,6)+33*p/3+2*j<F('.900')
assert F(1,3)-F('.3015')>37*p/3+2*j
assert F(5,6)+24*p+j<F('.900')
assert F(2,3)+25*p+j<F('.731')
assert 66*p<F('.170')
assert 10*p+5*j<F('.026')
assert 20*p/3+5*j<F('.018')
assert 66*p/3+5*j<F('.057')
assert 74*p/3<F('.064')
assert 10*p/3+5*j<F('.009')
u=F('.035'); t=5*p-2*u/30
assert 2*(u+7*p)<F('.106')
assert 2*(u+5*p)/3<F('.032')
assert (2*u+20*p)/3<F('.041')
assert 2*t+5*j<F('.021')
assert (4*t-2*u)/3+5*j< -F('.009')
assert (2*t-2*u)/3+5*j< -F('.016')
assert (1-j-66*p)/3>F('.276')
assert F(2,3)+66*p/3<F('.724')
assert F(1,3)+132*p/3<F('.447')
assert F('.276')>3*2*h
assert 2*F('.970')-F('.724')>5*2*h
assert F('.970')-F('.724')>3*2*h
assert 1-F('.724')>4*2*h
assert min(F('.94')-F('.724'),F('.66')-F('.447'),F('.44'))>6*h
assert h-j>F('.03439')>12*p
print("All constant margins valid.")


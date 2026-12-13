from itertools import combinations
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from math import comb
import sys
# One coordinate for each t,u,x,old row 0..2,new row 0..2, and the constant.
def unit(j):
    return [int(i==j) for i in range(10)]
def num(x):
    return [0]*9+[x]
def add(a,b):
    return [i+j for i,j in zip(a,b)]
def sub(a,b):
    return [i-j for i,j in zip(a,b)]
def verify(mode,l,i0,i1,tokens):
    t=(0,3240) if mode in ['X','F'] else (i0*2000,(i1+1)*2000)
    box=[t,(0,3240),(7200*i0,7200*(i1+1))]+[(-2232,2232)]*6+[(1,1)]
    low=lambda f:sum(min(c*x,c*y) for c,(x,y) in zip(f,box))
    old=[add(add(num(72000+24000*j),unit(0)),unit(j+3)) for j in range(3)]
    new=[add(add(num(72000+24000*j),unit(int(mode=='J'))),unit(j+6)) for j in range(3)]
    base=[o for j,o in enumerate(old) if j!=l]+[sub(num(144000),o) for o in old]
    xs=[];first=[];L={'F':4,'J':6,'N':6,'X':7}[mode];assert len(tokens)==4
    for token in tokens:
        seq=list(map(int,token))
        if mode=='F':h=base
        else:
            m=seq.pop(0)
            assert 0<=m<3
            h=[new[m]]+base+([unit(2)] if mode=='X' else [])
        assert sorted(seq)==list(range(len(h)))
        first.append(low(h[seq[0]]));assert first[-1]>=67896
        y=num(0)
        for pos,j in enumerate(seq[:L],1):
            y=add(y,h[j]);xs.append((pos,y))
    M=len(xs)
    S=[[F(0) for _ in range(M)] for _ in range(M)]
    for i,j in combinations(range(M),2):
        a,A=xs[i];b,B=xs[j]
        S[i][j]=max(F(low(sub(A,B)),min(a,L-b+2)), F(low(sub(B,A)),min(b,L-a+2)))
    n=0;gap=F(72000)
    for i,j,k in combinations(range(M),3):
        n+=1
        bound=max(S[i][j],S[i][k],S[j][k])
        assert bound>=4500,(mode,l,i0,i1,i,j,k,bound)
        gap=min(gap,bound)
    return (F(min(first),72000),gap/72000,n)
def check(data,fine=False):
    covered=Counter()
    count=0;rows=0; f=g=F(1000)
    for line in data.strip().splitlines():
        mode,ll,aa,bb,*s=line.strip().split()
        l,a,b=map(int,[ll,aa,bb])
        for i in range(a,b+1):covered[mode,l,i]+=1
        for (i,j) in ([(a,b)] if not fine else [(n,n) for n in range(a,b+1)]):
            f1,g1,n=verify(mode,l,i,j,s)
            count+=n;rows+=1;f=min(f,f1);g=min(g,g1)
    assert covered==Counter((m,l,b) for m,n in [('F',1),('J',12),('N',12),('X',20)] for l in range(3) for b in range(n))
    print('rows=%d trials=%d triples=%d minfirst=%s mingap=%s'%(rows,4*rows,count,f,g))
if __name__=='__main__':
    for fn in sys.argv[1:]:
        t=Path(fn).read_text()
        check(t)
        check(t,True)


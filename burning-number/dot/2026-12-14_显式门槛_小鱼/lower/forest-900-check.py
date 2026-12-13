"""Verify asymmetric boxes of forest-900.md; no search for permutations or trees."""
from itertools import combinations
from fractions import Fraction as F
from pathlib import Path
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
    t=(0,5256) if mode in ['X','F'] else (i0*2000,(i1+1)*2000)
    active=[(0,3096),(-2664,2952),(-2952,360)]
    main=[(0,864),(-2664,576),(-2952,2664)]
    oldbox=active if mode in ['X','F'] else main
    newbox=main if mode=='N' else active
    box=[t,(0,5256),(7200*i0,7200*(i1+1))]+oldbox+newbox+[(1,1)]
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
        first.append(low(h[seq[0]]));assert first[-1]>=72000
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

        assert bound>=4524
        gap=min(gap,bound)
    return (F(min(first),72000),gap/72000,n)

def check():
    text=Path(__file__).with_name('forest-900.md').read_text()
    table=text.split(chr(96)*3)[1].strip().splitlines()
    rows=set()
    count=0
    gap=F(1)
    first=F(10)
    for line in table:
        m,l,*tokens=line.split()
        l=int(l)
        assert (m,l) not in rows
        rows.add((m,l))
        f,g,n=verify(m,l,0,{'F':0,'J':11,'N':11,'X':19}[m],tokens)
        first=min(first,f)
        gap=min(gap,g)
        count+=n
        print(m,l,f,g,n)
    assert rows=={(m,i) for m in 'FJNX' for i in range(3)}
    assert count==23652 and first==1 and gap==F(377,6000)
    print('PASS: records',count,'minimum leading width',first,'minimum gap',gap)

def margins():
    k=340_000_000_000
    p=F(1,900)
    a=F('.03130')
    j=F(1,k)
    assert 2*a<F('.0627')<F(377,6000)
    assert F('.098')-31*p-2*j>2*a+3*j
    assert F('.080')-15*p-2*j>2*a+3*j
    assert F('.15')-3*p-2*j>2*a+3*j
    assert 31*F('1.804')+15*F('1.432')-46*2*a==F('74.5244')>F('74.5')
    assert F('.675')+3*p<F('.679')
    assert F('.5')-42*p-j>F('.453')
    assert F('.226')>54*p+j
    assert (1-85*p)/8>49*p+j
    assert F('.5')-2*j>4*49*p+3*j
    d0=49*p
    assert F(2,3)+2*d0/3+2*j<F('.716')
    assert F(5,6)+d0/3+2*j<F('.902')
    assert F(5,6)-2*d0/3-2*j>F('.796')
    assert F(5,6)+(F(92,3)+4)*p+2*j<F('.902')
    assert 10*p+5*j<F('.012')
    assert F(20,3)*p+5*j<F('.008')
    assert F('36.667')*p<F('.041')
    assert 2*d0/3+5*j<F('.037')
    assert 104*p+7*j-F('.073')<F('.043')
    assert 102*p+7*j-F('.073')<F('.041')
    assert F(208,3)*p+7*j-F('.073')<F('.005')
    assert F(10,3)*p+5*j<F('.005')
    assert (1-j-2*d0)/3>F('.297')
    assert F(2,3)+2*d0/3<F('.703')
    assert F('.297')>8*a
    assert a-j>F('.03129')>28*p
    print('all rational margins PASS')
if __name__=='__main__':
    margins()
    check()

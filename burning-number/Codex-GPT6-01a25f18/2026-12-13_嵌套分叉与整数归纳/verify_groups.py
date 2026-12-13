"""Exact checks of cyclic pairing in note 17. Python standard library."""
from random import Random
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'2026-12-12_全阶续推与反例约束'))
from construct_07 import cover_one

def assign(sizes,a):
    p=len(sizes)
    assert p>=2 and a>=15*p+5 and all(a<=v<4*a for v in sizes)
    even,odd=[sorted((i for i,t in enumerate(sizes) if t%2==par),key=lambda i:-sizes[i]) for par in range(2)]
    e,o=len(even),len(odd)
    b=p if p%2 else p+1
    start=o if 2*e>=p else p+b
    pool=sorted([(i,p+(i+b//2)%b) for i in range(p)],key=sum)
    assert len(set(map(sum,pool)))==p
    ans={};used=set();skips=0
    for ids,par in [(even,0),(odd,1)]:
        for j,i in enumerate(ids):
            while True:
                if not par:small=[start+j]
                elif 2*e>=p:small=[j,p+j+skips]
                else:small=list(pool[j+skips])
                B=sum(2*x+1 for x in small)
                R=(sizes[i]-1-B)//2
                assert B<=5*p+2 and max(small)<3*p and 5*p+1<=R<2*a
                if R not in used:break
                assert par
                skips+=1
                assert skips<=e
            assert not used.intersection(small)
            assert B+2*R+1==sizes[i]<=3*R+2
            if sizes[i]>=3*a:assert R>=a-1
            used.update([R]+small);ans[i]=(R,small)
    if len(used)==3*p:assert 0 in used
    return ans,skips

if __name__=='__main__':
    rng=Random(17005)
    tables=packets=skips=0
    for p in range(2,81):
        a=15*p+5
        for e in range(p+1):
            for trial in range(3):
                vals=[a+(rng.randrange(2*a) if trial else 0) for _ in range(p)]
                sizes=[x+int((x%2==1)!=(i>=e)) for i,x in enumerate(vals)]
                A,c=assign(sizes,a)
                tables+=1;packets+=len(A);skips+=c
    real=0
    for p in (5,6,12,13):
        a=15*p+5
        for e in [0,p//3,p//2,p-1,p]:
            ts=[a+int((a%2==1)!=(i>=e)) for i in range(p)]
            A,_=assign(ts,a)
            for i,t in enumerate(ts):
                R,small=A[i]
                g=[[] for _ in range(t)]
                for j in range(1,t):
                    parent=j-1 if j<9*t//10 else rng.randrange(j)
                    g[parent].append(j);g[j].append(parent)
                C,_=cover_one(g,set(range(t)),R,small)
                seen=set()
                for r,c in C.items():
                    q=[(c,-1,r)]
                    for u,x,d in q:
                        seen.add(u)
                        if d:q.extend((v,u,d-1) for v in g[u] if v!=x)
                assert len(seen)==t
                real+=1
    print('17: tables / groups / skipped collisions / actual groups checked:',tables,packets,skips,real)

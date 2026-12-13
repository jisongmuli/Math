"""Numerical cross-check of the integer part of 01. No tree enumeration.
Do not disable assertions. The inequalities in the text are the proof.
"""
from collections import Counter
from random import Random
from math import isqrt
rng=Random(714)
tot=Counter()
def checkslot(L,q,r,x):
    p=L-q
    z=q-r
    K=p+r
    assert len(x)==p and sum(x)<=(r+1)*L+q and x==sorted(x,reverse=True)
    def done(name,w,d):
        assert len(w)==p and len(d)==z
        labels=d+sum(w,[])
        assert len(labels)==len(set(labels)) and all(1<=v<=L for v in labels)
        assert all(sum(a)>b for a,b in zip(w,x)) and all(2*u-1>=L+q for u in d)
        tot[name]+=1
    if x[0]>L:
        assert r==0
        tot['oversize']+=1
        return
    if x[r]==L:
        assert sum(x[r+1:])<=q
        tot['full']+=1
        return
    bad=[i for i,b in enumerate(x) if b>=K-i]
    if len(bad)<=r:
        slots=[[L-i if i<r else K-i] for i in range(p)]
        for j,i in enumerate(bad):slots[i].append(j+1)
        return done('direct',slots,list(range(p+1,L-r+1)))
    w=bad[-1]+1
    if r==0:
        assert w in (1,p)
        if w==p:
            assert x[-1]>=1 and sum(b-1 for b in x)<=2*q
            tot['thin']+=1;return
        return done('r0 first',[[L]]+[[i] for i in range(p-1,0,-1)],list(range(p,L)))
    if r==1 and w==p:
        assert x[0]>=p+1 or x[-2]>=3
        tot['r1 late']+=1;return
    assert 4*(w-1-r)<q and 2*w<=K
    assert 2*(L-w-z+1)-1>=L+q
    b=w-r
    keep=[]
    for j in range(1,b+1):
        keep.append(max(x[p-j]+1,keep[-1]+1 if keep else 1))
        assert keep[-1]<=r+j
    slots=[None]*p
    pairs=[i for i in range(1,w+1) if i not in keep]
    for j,v in enumerate(pairs):slots[j]=[v,L+1-v]
    for j,v in enumerate(keep):
        slots[p-1-j]=[v];slots[r+j]=[L+1-v]
    for j in range(w,K-w):slots[j]=[K-j]
    kind='symmetric'
    if sum(slots[r])<=x[r]:
        assert x[-1]==1 and x[r]<L and x[r-1]<L
        assert slots[0]==[1,L] and slots[r]==[L-1]
        slots[0],slots[r-1]=slots[r-1],slots[0]
        slots[r-1]=[1,L-1];slots[r]=[L]
        kind='shift'
    done(kind,slots,list(range(L-w-z+1,L-w+1)))
def test():
    for q in range(0,121):
        L=(7*q+1)//2+9
        p=L-q
        for r in range(q+1):
            K=p+r
            R=q*(r+2)-r*(r+1)//2
            for t in range(p-r):
                if t*(p-1-t)>R:continue
                w=t+1+r
                if r==0:assert w in (1,p);continue
                if w==p:assert r==1;continue
                assert 4*t<q and 2*w<=K
                for j in range(2,t+2):
                    for i in {1,j}:
                        A=r+j;Z=p-i+1
                        assert Z-w>=q
                        assert 2*(A*(L+i-j)-(r+1)*L-q)+min(0,Z-2*A)*(q+3)>0
                tot['parameter']+=1
            if q>40 and rng.random()>.03:continue
            budget=(r+1)*L+q
            for c in (0,1,2,3):
                if p*c>budget:continue
                # move mass to a near-diagonal vector, or to a plateau
                for i in {r+1,max(1,r),min(p,r+2),p-1,p,rng.randrange(1,p+1)}:
                    v=min(L,c+(budget-p*c)//i)
                    checkslot(L,q,r,[v]*i+[c]*(p-i))
                    x=[max(c,K-j) for j in range(i)]+[c]*(p-i)
                    if sum(x)<=budget:checkslot(L,q,r,x)
            for _ in range(5):
                x=[0]*p
                left=budget
                while left>0:
                    j=rng.randrange(1,p+1)
                    h=min(left//j,L-x[0])
                    if not h:break
                    h=rng.randrange(1,h+1)
                    for a in range(j):x[a]+=h
                    left-=h*j
                checkslot(L,q,r,x)
    print('PASS',dict(tot))
if __name__=='__main__':test()
